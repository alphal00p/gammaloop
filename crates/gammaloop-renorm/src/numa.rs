//! NUMA binding of workers: each worker runs as
//! `numactl --cpunodebind=N --preferred=N <command>` on a node with free memory,
//! workers spread round robin over the
//! chosen nodes.

use std::path::{Path, PathBuf};

use crate::config::NumaSetting;

/// Free memory (MB) of each NUMA node, from
/// `/sys/devices/system/node/node*/meminfo`.
pub fn node_free_mb(sys: &Path) -> Vec<(u32, f64)> {
    let mut out = Vec::new();
    let Ok(rd) = std::fs::read_dir(sys) else {
        return out;
    };
    for e in rd.flatten() {
        let name = e.file_name().to_string_lossy().into_owned();
        let Some(num) = name
            .strip_prefix("node")
            .and_then(|n| n.parse::<u32>().ok())
        else {
            continue;
        };
        let Ok(text) = std::fs::read_to_string(e.path().join("meminfo")) else {
            continue;
        };
        for line in text.lines() {
            // "Node 2 MemFree:        94942856 kB"
            if line.contains("MemFree:")
                && let Some(kb) = line
                    .split_whitespace()
                    .rev()
                    .nth(1)
                    .and_then(|x| x.parse::<f64>().ok())
            {
                out.push((num, kb / 1024.0));
            }
        }
    }
    out.sort_by_key(|x| x.0);
    out
}

/// `MemTotal` (MB) of one NUMA node, from
/// `/sys/devices/system/node/node<n>/meminfo`.
pub fn node_total_mb(sys: &Path, n: u32) -> Option<f64> {
    let text = std::fs::read_to_string(sys.join(format!("node{n}")).join("meminfo")).ok()?;
    text.lines()
        .find(|l| l.contains("MemTotal:"))
        .and_then(|l| l.split_whitespace().rev().nth(1))
        .and_then(|x| x.parse::<f64>().ok())
        .map(|kb| kb / 1024.0)
}

/// The NUMA nodes workers are bound to (empty: no binding).
pub fn choose_nodes(setting: &NumaSetting, min_free_mb: f64) -> Vec<u32> {
    choose_nodes_in(Path::new("/sys/devices/system/node"), setting, min_free_mb)
}

/// [`choose_nodes`] on the node directory `sys`.
pub fn choose_nodes_in(sys: &Path, setting: &NumaSetting, min_free_mb: f64) -> Vec<u32> {
    match setting {
        NumaSetting::Nodes(v) => v.clone(),
        NumaSetting::Mode(m) if m == "auto" => {
            let mut free = node_free_mb(sys);
            // most free memory first; at least `min_free_mb`
            free.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
            free.into_iter()
                .filter(|(_, f)| *f >= min_free_mb)
                .map(|(n, _)| n)
                .collect()
        }
        _ => Vec::new(),
    }
}

/// The argv prefix that binds worker `i`: CPUs on its domain, memory
/// preferred there (`strict`: bound there, `--membind`, an explicit choice).
pub fn bind_prefix(numactl: &str, nodes: &[u32], worker: usize, strict: bool) -> Vec<String> {
    if nodes.is_empty() {
        return Vec::new();
    }
    let n = nodes[worker % nodes.len()];
    vec![
        numactl.to_owned(),
        format!("--cpunodebind={n}"),
        if strict {
            format!("--membind={n}")
        } else {
            format!("--preferred={n}")
        },
    ]
}

/// The argv prefix that puts a worker into a systemd user scope inside the
/// drive's slice (the slice carries the group's memory ceiling).
pub fn scope_prefix(slice: &str) -> Vec<String> {
    vec![
        "systemd-run".into(),
        "--user".into(),
        "--scope".into(),
        "--quiet".into(),
        "--collect".into(),
        format!("--slice={slice}"),
        "-p".into(),
        "MemorySwapMax=0".into(),
    ]
}

/// Stops a slice and removes its runtime settings (best effort).
pub fn remove_slice(slice: &str) {
    // its cgroup, read first: systemd may unload the unit and leave the empty directory behind
    let cgroup = std::process::Command::new("systemctl")
        .args(["--user", "show", "-p", "ControlGroup", "--value", slice])
        .output()
        .ok()
        .map(|o| String::from_utf8_lossy(&o.stdout).trim().to_owned())
        .filter(|c| c.starts_with('/'));
    // stop only: `systemctl revert` (or any daemon-reload) makes the user manager reload every
    // unit, for every user process at once; the runtime settings of `set_slice_ceiling` are
    // removed as files instead (the stopped slice is unloaded; nothing reads them again)
    let _ = std::process::Command::new("systemctl")
        .args(["--user", "stop", slice])
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::null())
        .status();
    if let Some(d) = runtime_dropin_dir(slice) {
        let _ = std::fs::remove_dir_all(d);
    }
    if let Some(c) = cgroup {
        // empty child cgroups (the workers' scopes) first; only empty directories can be removed, so
        // a slice still in use is never touched. systemd's own teardown may lag: a few retries
        let dir = std::path::PathBuf::from(format!("/sys/fs/cgroup{c}"));
        for _ in 0..40 {
            if !dir.exists() {
                break;
            }
            if let Ok(rd) = std::fs::read_dir(&dir) {
                for e in rd.flatten() {
                    if e.file_type().is_ok_and(|t| t.is_dir()) {
                        let _ = std::fs::remove_dir(e.path());
                    }
                }
            }
            if std::fs::remove_dir(&dir).is_ok() {
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(50));
        }
    }
}

/// The directory of the runtime settings `systemctl --user set-property --runtime` writes for
/// a unit (`$XDG_RUNTIME_DIR/systemd/user.control/<unit>.d`).
pub fn runtime_dropin_dir(unit: &str) -> Option<PathBuf> {
    let base = std::env::var_os("XDG_RUNTIME_DIR")
        .map(PathBuf::from)
        // SAFETY: getuid has no preconditions.
        .unwrap_or_else(|| PathBuf::from(format!("/run/user/{}", unsafe { libc::getuid() })));
    (unit.starts_with("gammaloop_renorm_") && unit.ends_with(".slice"))
        .then(|| base.join("systemd/user.control").join(format!("{unit}.d")))
}

/// No core files from this process and its children (the driver, its workers): an abort
/// (a crash class of the synthetic back-end, a refused allocation) leaves its message in the
/// log, not a core of the whole address space on the host's root file system.
pub fn no_core_dumps() {
    let zero = libc::rlimit {
        rlim_cur: 0,
        rlim_max: 0,
    };
    // SAFETY: setrlimit with a valid pointer; lowering a limit cannot fail for lack of rights.
    unsafe {
        libc::setrlimit(libc::RLIMIT_CORE, &zero);
    }
}

/// The cgroup directory of this user's systemd manager
/// (`/sys/fs/cgroup/user.slice/user-<uid>.slice/user@<uid>.service`), from
/// this process's own cgroup; `None` outside it.
pub fn user_manager_cgroup() -> Option<PathBuf> {
    let text = std::fs::read_to_string("/proc/self/cgroup").ok()?;
    let path = text.lines().find_map(|l| l.strip_prefix("0::"))?;
    let end = path.find(".service")? + ".service".len();
    let base = &path[..end];
    base.rsplit('/')
        .next()
        .is_some_and(|n| n.starts_with("user@"))
        .then(|| PathBuf::from(format!("/sys/fs/cgroup{base}")))
}

/// Removes the empty cgroup directories that inactive driver slices left
/// behind (systemd unloads a slice and may keep its directory when its last
/// scope ends late, e.g. after a worker crash). Only directories of
/// `gammaloop_renorm_*.slice` whose unit is not active, and only empty ones
/// (`rmdir` refuses others). Returns the names of those removed.
pub fn sweep_stale_slice_dirs(base: &Path) -> Vec<String> {
    let Ok(rd) = std::fs::read_dir(base) else {
        return Vec::new();
    };
    let mut removed = Vec::new();
    for e in rd.flatten() {
        let name = e.file_name().to_string_lossy().into_owned();
        if !(name.starts_with("gammaloop_renorm_") && name.ends_with(".slice")) {
            continue;
        }
        let active = std::process::Command::new("systemctl")
            .args(["--user", "is-active", &name])
            .output()
            .map(|o| String::from_utf8_lossy(&o.stdout).trim() == "active")
            .unwrap_or(true);
        if active {
            continue;
        }
        let dir = e.path();
        if let Ok(sub) = std::fs::read_dir(&dir) {
            for c in sub.flatten() {
                if c.file_type().is_ok_and(|t| t.is_dir()) {
                    let _ = std::fs::remove_dir(c.path());
                }
            }
        }
        if std::fs::remove_dir(&dir).is_ok() {
            removed.push(name);
        }
    }
    removed
}

/// Sets the slice's memory ceiling (`MemoryMax`, swap 0), at runtime.
pub fn set_slice_ceiling(slice: &str, max_mb: f64) -> eyre::Result<()> {
    let out = std::process::Command::new("systemctl")
        .args(["--user", "set-property", "--runtime", slice])
        .arg(format!("MemoryMax={}M", max_mb.floor() as u64))
        .arg("MemorySwapMax=0")
        .output()
        .map_err(|e| eyre::eyre!("systemctl --user set-property {slice}: {e}"))?;
    if !out.status.success() {
        return Err(eyre::eyre!(
            "systemctl --user set-property {slice} failed: {}",
            String::from_utf8_lossy(&out.stderr).trim()
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn prefixes_spread_round_robin() {
        let nodes = vec![2, 5];
        assert_eq!(
            bind_prefix("numactl", &nodes, 0, false),
            vec!["numactl", "--cpunodebind=2", "--preferred=2"]
        );
        assert_eq!(
            bind_prefix("numactl", &nodes, 0, true),
            vec!["numactl", "--cpunodebind=2", "--membind=2"]
        );
        assert_eq!(
            bind_prefix("numactl", &nodes, 3, false)[1],
            "--cpunodebind=5"
        );
        assert!(bind_prefix("numactl", &[], 3, false).is_empty());
        assert_eq!(scope_prefix("x.slice")[5], "--slice=x.slice");
        assert!(choose_nodes(&NumaSetting::Mode("off".into()), 0.0).is_empty());
        assert_eq!(choose_nodes(&NumaSetting::Nodes(vec![1]), 0.0), vec![1]);
    }

    // `auto` takes only nodes with at least `numa_min_free_mb` free, most free first
    #[test]
    fn auto_takes_the_nodes_with_enough_free_memory() {
        let dir = tempfile::tempdir().unwrap();
        for (n, kb) in [(0, 2_048_000u64), (1, 30_720_000), (2, 25_600_000)] {
            let d = dir.path().join(format!("node{n}"));
            std::fs::create_dir_all(&d).unwrap();
            std::fs::write(
                d.join("meminfo"),
                format!("Node {n} MemTotal: 99999999 kB\nNode {n} MemFree: {kb} kB\n"),
            )
            .unwrap();
        }
        let auto = NumaSetting::Mode("auto".into());
        assert_eq!(choose_nodes_in(dir.path(), &auto, 20_000.0), vec![1, 2]);
        assert_eq!(choose_nodes_in(dir.path(), &auto, 1.0), vec![1, 2, 0]);
        assert!(choose_nodes_in(dir.path(), &auto, 40_000.0).is_empty());
    }

    #[test]
    fn meminfo_is_parsed() {
        let dir = tempfile::tempdir().unwrap();
        let n = dir.path().join("node3");
        std::fs::create_dir_all(&n).unwrap();
        std::fs::write(
            n.join("meminfo"),
            "Node 3 MemTotal:       1000 kB\nNode 3 MemFree:        2048 kB\n",
        )
        .unwrap();
        assert_eq!(node_free_mb(dir.path()), vec![(3, 2.0)]);
    }
}
