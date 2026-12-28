//! Digests of files and folders, and the search for a file or a folder by its digest.

use std::{
    collections::{BTreeMap, HashMap},
    ffi::OsString,
    fs::{self, File},
    io::{self, Read, Seek, SeekFrom, Write},
    path::{Path, PathBuf},
};

use flate2::read::MultiGzDecoder;
use sha2::{Digest, Sha256};

use crate::list::Input;

/// The SHA-256 of `bytes`, in lower-case hexadecimal digits.
pub fn sha256_of(bytes: &[u8]) -> String {
    hex(&Sha256::digest(bytes))
}

fn hex(digest: &[u8]) -> String {
    digest.iter().map(|byte| format!("{byte:02x}")).collect()
}

/// The SHA-256 and the length of what `reader` gives.
fn read_digest(mut reader: impl Read) -> io::Result<(String, u64)> {
    let mut hasher = Sha256::new();
    let bytes = io::copy(&mut reader, &mut hasher)?;
    Ok((hex(&hasher.finalize()), bytes))
}

/// The SHA-256 and the length of the file `path`, as it is.
pub fn file(path: &Path) -> io::Result<(String, u64)> {
    read_digest(File::open(path)?)
}

/// The SHA-256 and the length of the text that the packed file `path` holds.
pub fn unpacked(path: &Path) -> io::Result<(String, u64)> {
    read_digest(MultiGzDecoder::new(File::open(path)?))
}

/// The digest of a folder, the sum of the lengths and the number of its files.
///
/// It is the SHA-256 of one line `SHA256  PATH` for every file, in the order of the bytes
/// of the paths, which are relative to the folder: the output of `sha256sum` on the
/// sorted files.
pub fn folder(path: &Path) -> io::Result<(String, u64, u64)> {
    let mut lines = String::new();
    let mut total = 0;
    let files = files_below(path)?;
    for name in &files {
        let (sha256, bytes) = file(&path.join(name))?;
        total += bytes;
        lines.push_str(&format!("{sha256}  {name}\n"));
    }
    Ok((sha256_of(lines.as_bytes()), total, files.len() as u64))
}

/// The relative paths of all files below `path`, in the order of their bytes. A link to a
/// file counts as the file; a link to a folder is refused.
pub fn files_below(path: &Path) -> io::Result<Vec<String>> {
    let text = |name: OsString| {
        name.into_string()
            .map_err(|name| io::Error::other(format!("the name {name:?} is no text")))
    };
    let (files, others) = names_below(path, &text)?;
    match others.first() {
        Some(name) => Err(io::Error::other(format!(
            "{} is a link to a folder or to nothing, or no file",
            path.join(name).display()
        ))),
        None => Ok(files),
    }
}

/// The relative paths of all files below `path`, and those of what is neither a file nor a
/// folder, each in the order of their bytes. `text` reads a name.
pub(crate) fn names_below(
    path: &Path,
    text: &dyn Fn(OsString) -> io::Result<String>,
) -> io::Result<(Vec<String>, Vec<String>)> {
    fn collect(
        path: &Path,
        prefix: &str,
        text: &dyn Fn(OsString) -> io::Result<String>,
        names: &mut [Vec<String>; 2],
    ) -> io::Result<()> {
        for entry in fs::read_dir(path)? {
            let entry = entry?;
            let name = format!("{prefix}{}", text(entry.file_name())?);
            if entry.file_type()?.is_dir() {
                collect(&entry.path(), &format!("{name}/"), text, names)?;
            } else {
                let is_file = fs::metadata(entry.path()).is_ok_and(|data| data.is_file());
                names[usize::from(!is_file)].push(name);
            }
        }
        Ok(())
    }
    let mut names = [Vec::new(), Vec::new()];
    collect(path, "", text, &mut names)?;
    let [mut files, mut others] = names;
    files.sort_unstable();
    others.sort_unstable();
    Ok((files, others))
}

/// All files and folders below the folders in which inputs are looked for.
#[derive(Default)]
pub struct Search {
    files: Vec<(PathBuf, u64)>,
    /// The number and the sum of the lengths of the files; `None` with a link to a folder in it.
    folders: BTreeMap<PathBuf, Option<(u64, u64)>>,
    /// The digests that were needed so far, of the packed text where the flag is set.
    digests: HashMap<(PathBuf, bool), String>,
}

/// A file or a folder with the wanted digest.
pub struct Found {
    path: PathBuf,
    packed: bool,
}

impl Search {
    /// Lists everything below `roots`. Links to folders are not followed.
    pub fn new(roots: &[PathBuf]) -> io::Result<Self> {
        let mut search = Self::default();
        for root in roots {
            let named = |error| io::Error::other(format!("{}: {error}", root.display()));
            search
                .add(&fs::canonicalize(root).map_err(named)?)
                .map_err(named)?;
        }
        Ok(search)
    }

    fn add(&mut self, path: &Path) -> io::Result<Option<(u64, u64)>> {
        let mut sum = Some((0, 0));
        for entry in fs::read_dir(path)? {
            let entry = entry?;
            let below = if entry.file_type()?.is_dir() {
                self.add(&entry.path())?
            } else {
                match fs::metadata(entry.path()) {
                    Ok(data) if data.is_file() => {
                        self.files.push((entry.path(), data.len()));
                        Some((1, data.len()))
                    }
                    // A link to a folder or to nothing: no folder around it has a digest.
                    _ => None,
                }
            };
            sum = sum.zip(below).map(|(a, b)| (a.0 + b.0, a.1 + b.1));
        }
        self.folders.insert(path.to_owned(), sum);
        Ok(sum)
    }

    /// The file or folder with the digest of `input`, if there is one. A file `*.gz` stands
    /// for the text in it, unless the name of the input ends in `.gz` too.
    pub fn find(&mut self, input: &Input) -> io::Result<Option<Found>> {
        if let Some(files) = input.files {
            for (path, sum) in &self.folders {
                if *sum == Some((files, input.bytes)) {
                    let key = (path.clone(), false);
                    let sha256 = match self.digests.get(&key) {
                        Some(sha256) => sha256.clone(),
                        None => folder(path)?.0,
                    };
                    let equal = sha256 == input.sha256;
                    self.digests.insert(key, sha256);
                    if equal {
                        return Ok(Some(Found {
                            path: path.clone(),
                            packed: false,
                        }));
                    }
                }
            }
            return Ok(None);
        }
        let as_it_is = input.name.ends_with(".gz");
        for (path, bytes) in &self.files {
            let packed = !as_it_is && path.extension().is_some_and(|end| end == "gz");
            let length = if packed {
                packed_length(path)?
            } else {
                Some(*bytes)
            };
            // The last four bytes of a packed file hold the length of the text modulo 2^32.
            let wanted = if packed {
                input.bytes % (1 << 32)
            } else {
                input.bytes
            };
            if length != Some(wanted) {
                continue;
            }
            let key = (path.clone(), packed);
            let sha256 = match self.digests.get(&key) {
                Some(sha256) => sha256.clone(),
                // A file that is not packed in spite of its name has no digest.
                None if packed => unpacked(path).map(|found| found.0).unwrap_or_default(),
                None => file(path)?.0,
            };
            let equal = sha256 == input.sha256;
            self.digests.insert(key, sha256);
            if equal {
                return Ok(Some(Found {
                    path: path.clone(),
                    packed,
                }));
            }
        }
        Ok(None)
    }
}

fn packed_length(path: &Path) -> io::Result<Option<u64>> {
    let mut packed = File::open(path)?;
    if packed.metadata()?.len() < 18 {
        return Ok(None);
    }
    packed.seek(SeekFrom::End(-4))?;
    let mut length = [0; 4];
    packed.read_exact(&mut length)?;
    Ok(Some(u32::from_le_bytes(length).into()))
}

impl Found {
    /// A copy at `target`, so that no call can change the file or the folder itself.
    pub fn copy_to(&self, target: &Path) -> io::Result<()> {
        if let Some(parent) = target.parent() {
            fs::create_dir_all(parent)?;
        }
        if self.packed {
            let mut copy = File::create_new(target)?;
            io::copy(&mut MultiGzDecoder::new(File::open(&self.path)?), &mut copy)?;
            return copy.flush();
        }
        if self.path.is_file() {
            return fs::copy(&self.path, target).map(|_| ());
        }
        fs::create_dir(target)?;
        for name in files_below(&self.path)? {
            let copy = target.join(&name);
            if let Some(parent) = copy.parent() {
                fs::create_dir_all(parent)?;
            }
            fs::copy(self.path.join(&name), copy)?;
        }
        Ok(())
    }
}
