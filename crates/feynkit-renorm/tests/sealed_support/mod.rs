//! Sealed graph archives for tests, in the form of the seal and of its chunk table.

use std::path::Path;

use feynkit_renorm::group_graphs::sha256_hex;

/// One graph file: its id and its text.
pub type File = (String, String);

/// One class to seal: its name, stage, ghost number and the graph files of its chunks.
pub type Class<'a> = (&'a str, &'a str, i32, Vec<Vec<File>>);

pub fn pack(files: &[File]) -> Vec<u8> {
    let mut tar = tar::Builder::new(Vec::new());
    for (id, text) in files {
        let mut h = tar::Header::new_ustar();
        h.set_size(text.len() as u64);
        h.set_mode(0o644);
        tar.append_data(&mut h, format!("{id}.dot"), text.as_bytes()).unwrap();
    }
    zstd::encode_all(&tar.into_inner().unwrap()[..], 3).unwrap()
}

/// Writes the archives below `dir/tree`; returns the texts of the seal and of the chunk table.
pub fn seal_files(dir: &Path, model_sha256: &str, classes: &[Class]) -> (String, String) {
    let packed: Vec<Packed> = classes
        .iter()
        .map(|(class, stage, ghost, chunks)| (*class, *stage, *ghost, chunks.iter().map(|f| (pack(f), f.len())).collect()))
        .collect();
    seal_packed(dir, model_sha256, &packed)
}

/// One class to seal: its name, stage, ghost number and its chunks, each its bytes and its number of graphs.
pub type Packed<'a> = (&'a str, &'a str, i32, Vec<(Vec<u8>, usize)>);

/// [`seal_files`] with the bytes of the chunks. A class without chunks gets no archive.
pub fn seal_packed(dir: &Path, model_sha256: &str, classes: &[Packed]) -> (String, String) {
    let mut seal = format!("#graphpack seal 1\n#model\t{model_sha256}\tfile\n#class\tstage\tghost\tlegs\tL3\tL2\tL3_chunks\n");
    let mut rows = String::new();
    for (class, stage, ghost, chunks) in classes {
        let to = dir.join("tree").join(class);
        std::fs::create_dir_all(&to).unwrap();
        let mut all = Vec::new();
        for (k, (p, graphs)) in chunks.iter().enumerate() {
            rows += &format!("{class}\t{k}\t{}\t{}\t{graphs}\t{}\n", all.len(), p.len(), sha256_hex(p));
            all.extend(p);
        }
        let _ = std::fs::remove_file(to.join("L3.tar.zst"));
        if !chunks.is_empty() {
            std::fs::write(to.join("L3.tar.zst"), all).unwrap();
        }
        let graphs: usize = chunks.iter().map(|(_, n)| n).sum();
        seal += &format!("{class}\t{stage}\t{ghost}\t{}\t{graphs}\t7\t{}\n", class.split('_').count(), chunks.len());
    }
    seal += &format!("#end\t{} classes\n", classes.len());
    let n = rows.lines().count();
    let head = format!("#graphpack chunks 1\n#seal\t{}\n#part\tL3\n#class\tchunk\toffset\tlength\tgraphs\tsha256\n", sha256_hex(seal.as_bytes()));
    (seal, format!("{head}{rows}#end\t{n} chunks\n"))
}
