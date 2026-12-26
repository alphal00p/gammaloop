//! A cut: named graphs out of sealed folders, in folders of the same form with a seal of their own that names the one
//! they were taken from. Units, packs, account and gate of a run over a cut are those of any run. A cut is what a sample
//! is, a repair of the graphs a run left open, a part of a class (one graph of each orbit of its legs), a share of the
//! work for another machine.
//!
//! Every graph taken is the sealed one: its class's tables are compared with the seal, its chunk with the chunk table, its
//! DOT file with the manifest.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::Path;

use eyre::{Result, WrapErr, eyre};

use super::seal::{Seal, SealInput, ToSeal, write_seal};
use super::source::{TAR, sealed_chunk, sealed_tables, tar_files, write_graph_files};
use crate::fsutil::sha256_hex;

/// The class of a graph id `<class>-<16 hex digits>`.
pub fn class_of(id: &str) -> Result<&str> {
    id.rsplit_once('-').map(|(c, _)| c).ok_or_else(|| eyre!("REFUSED [GraphId] {id:?} is not <class>-<number>"))
}

/// Cuts the graphs `ids` out of the folders `tree/<class>` into `out/graphs/<class>` in units of `per_unit` graphs, and
/// writes the seal `out/SEAL.tsv`, which names the seal they were taken from.
///
/// # Errors
///
/// A graph that is not in the sealed folders; a class whose tables are not the seal's; a file that is not the
/// manifest's.
pub fn cut(tree: &Path, seal: &SealInput, ids: &BTreeSet<String>, per_unit: usize, out: &Path) -> Result<SealInput> {
    if ids.is_empty() || per_unit == 0 {
        return Err(eyre!("a cut needs a graph and a size of its units"));
    }
    let seal = Seal::read(seal)?;
    let mut wanted: BTreeMap<&str, BTreeSet<&str>> = BTreeMap::new();
    for id in ids {
        wanted.entry(class_of(id)?).or_default().insert(id);
    }
    let mut sealed = Vec::new();
    for (class, mut ids) in wanted {
        let s = seal.classes.get(class).ok_or_else(|| eyre!("REFUSED [NotTheSealedClasses] class {class} is not in the seal"))?;
        let dir = tree.join(class);
        let (table, rows) = sealed_tables(&dir, &seal, s)?;
        let mut tar = File::open(dir.join(TAR)).wrap_err_with(|| format!("class {class}"))?;
        let mut graphs = Vec::with_capacity(ids.len());
        for (k, ((offset, length, _), rows)) in table.iter().zip(&rows).enumerate() {
            if !rows.iter().any(|r| ids.contains(r.id.as_str())) {
                continue;
            }
            let mut packed = vec![0u8; usize::try_from(*length)?];
            tar.seek(SeekFrom::Start(*offset))?;
            tar.read_exact(&mut packed)?;
            let mut files: BTreeMap<String, Vec<u8>> = tar_files(&sealed_chunk(&seal, class, k, &packed)?)?.into_iter().collect();
            for r in rows.iter().filter(|r| ids.contains(r.id.as_str())) {
                let dot = files.remove(&format!("{}.dot", r.id)).filter(|d| sha256_hex(d) == r.dot);
                let dot = dot.ok_or_else(|| eyre!("REFUSED [GraphsNotTheUnit] {}: its file is not the manifest's", r.id))?;
                graphs.push((r.id.clone(), r.content.clone(), dot));
            }
        }
        for (id, _, _) in &graphs {
            ids.remove(id.as_str());
        }
        if !ids.is_empty() {
            return Err(eyre!("REFUSED [NotTheSealedGraphs] {} graphs are not in class {class}: {:?}", ids.len(), ids.iter().take(5).collect::<Vec<_>>()));
        }
        let cut: Vec<Vec<_>> = graphs.chunks(per_unit).map(<[_]>::to_vec).collect();
        write_graph_files(&out.join("graphs").join(class), class, s.ghost_number, &seal.model_sha256, &cut)?;
        let (class, stage) = (class.to_owned(), s.stage.clone());
        sealed.push(ToSeal { class, stage, ghost_number: s.ghost_number, graphs: graphs.len(), chunks: cut.len() });
    }
    let made_by = format!("a cut of {} graphs", ids.len());
    write_seal(&out.join("SEAL.tsv"), &out.join("graphs"), &made_by, Some(&seal), &seal.model_sha256, &sealed)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::packed::source::build_index;
    use crate::packed::standin::{MadeClass, make_inputs};

    #[test]
    fn a_cut_holds_the_sealed_graphs_and_nothing_else() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("root");
        let class = |name: &str| MadeClass { class: name.into(), ghost_number: 0, units: 3 };
        let index = make_inputs(&root, &[class("B_B"), class("H_H")], 4, &BTreeMap::new(), 2).unwrap();
        let seal = SealInput {
            path: root.join("SEAL.tsv"),
            sha256: index.seal_sha256.clone(),
            chunks: root.join("CHUNKS.tsv"),
            chunks_sha256: index.chunk_table_sha256.clone(),
        };
        let ids: BTreeSet<String> = ["B_B-00000001", "B_B-00002000", "B_B-00002003"].map(str::to_owned).into();
        let out = dir.path().join("cut");
        let own = cut(&root.join("graphs"), &seal, &ids, 2, &out).unwrap();
        let small = build_index(&out, &own, None, 1).unwrap();
        assert_eq!(small.cut_from, Some([index.seal_sha256.clone(), index.chunk_table_sha256.clone()]));
        assert_eq!((small.classes.len(), small.classes["B_B"].graphs, small.classes["B_B"].units), (1, 3, 2));
        let got = [small.graphs("B_B", 0).unwrap(), small.graphs("B_B", 1).unwrap()].concat();
        let from = [index.graphs("B_B", 0).unwrap(), index.graphs("B_B", 2).unwrap()].concat();
        assert_eq!(got.iter().map(|g| g.id.clone()).collect::<BTreeSet<_>>(), ids);
        assert!(got.iter().all(|g| from.contains(g)));
        // a graph nobody sealed, and a class nobody sealed
        for id in ["B_B-00009000", "C_C-00000000"] {
            assert!(cut(&root.join("graphs"), &seal, &[id.to_owned()].into(), 2, &dir.path().join("x")).is_err(), "{id}");
        }
        assert!(class_of("B").is_err());
    }
}
