//! The envelope of every control record: one writer and one reader.
//!
//! A record is one line of compact JSON, `{"format":…,"version":…,"kind":…,"writer":{…},"payload":…,
//! "record_sha256":"<64 hex>"}` and a newline, at most 256 MiB. `record_sha256` is the sha256 of the bytes as
//! written without that field (the record with `,"record_sha256":"…"` taken out); the reader verifies those
//! bytes before it parses anything and never serialises again. The kind is a name the reader compares; no
//! policy hangs on it. The writer decodes its own bytes first and refuses a payload that does not come back
//! equal (a NaN). The writer's stamp is returned, not compared: its caller compares it.

use eyre::{Result, eyre};
use serde::de::DeserializeOwned;
use serde::{Deserialize, Serialize};

use super::dir::{Dir, Read};
use crate::fsutil::sha256_hex;

const FORMAT: &str = "gammaloop-renorm.runctl";
const VERSION: u32 = 3;
/// The largest record; lowered in the unit tests, which write and read records above it.
const MAX_BYTES: usize = if cfg!(test) { 1 << 20 } else { 256 << 20 };

const TAIL_KEY: &[u8] = b",\"record_sha256\":\"";
const TAIL_END: &[u8] = b"\"}\n";
const TAIL_LEN: usize = TAIL_KEY.len() + 64 + TAIL_END.len();

/// Who wrote a record: the run, and the attempt, slot and session for a record inside one.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Stamp {
    pub run_id: String,
    pub attempt: Option<u64>,
    pub slot: Option<u32>,
    pub session: Option<u32>,
}

/// A verified record.
#[derive(Debug, Clone, PartialEq)]
pub struct Record<T> {
    pub kind: String,
    pub writer: Stamp,
    pub payload: T,
    pub record_sha256: String,
}

#[derive(Serialize)]
struct BodyOut<'a, T> {
    format: &'a str,
    version: u32,
    kind: &'a str,
    writer: &'a Stamp,
    payload: &'a T,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct BodyIn<T> {
    format: String,
    version: u32,
    kind: String,
    writer: Stamp,
    payload: T,
}

/// The record of the envelope `body` (compact JSON of one object): its checksum field put before its last brace.
fn seal(mut body: Vec<u8>) -> Vec<u8> {
    let sha = sha256_hex(&body);
    body.pop();
    body.extend_from_slice(TAIL_KEY);
    body.extend_from_slice(sha.as_bytes());
    body.extend_from_slice(TAIL_END);
    body
}

/// The bytes of a record of `kind` written by `writer`.
pub fn encode<T: Serialize>(kind: &str, writer: &Stamp, payload: &T) -> Result<Vec<u8>> {
    let body = serde_json::to_vec(&BodyOut {
        format: FORMAT,
        version: VERSION,
        kind,
        writer,
        payload,
    })?;
    let bytes = seal(body);
    if bytes.len() > MAX_BYTES {
        return Err(eyre!(
            "a record of kind {kind} of {} bytes, above the bound of {MAX_BYTES}",
            bytes.len()
        ));
    }
    Ok(bytes)
}

/// Verifies and parses the bytes of a record of `kind`; Err is why they are Corrupt.
pub fn decode<T: DeserializeOwned>(
    bytes: &[u8],
    kind: &str,
) -> std::result::Result<Record<T>, String> {
    if bytes.len() > MAX_BYTES {
        return Err(format!(
            "{} bytes, above the bound of {MAX_BYTES}",
            bytes.len()
        ));
    }
    if bytes.len() < TAIL_LEN + 2 || !bytes.ends_with(TAIL_END) {
        return Err(format!(
            "no checksum at its end ({} bytes: truncated or not a record)",
            bytes.len()
        ));
    }
    let k = bytes.len() - TAIL_LEN;
    if &bytes[k..k + TAIL_KEY.len()] != TAIL_KEY {
        return Err("no record_sha256 at its end".into());
    }
    let mut body = bytes[..k].to_vec();
    body.push(b'}');
    let sha = sha256_hex(&body);
    if sha.as_bytes() != &bytes[k + TAIL_KEY.len()..bytes.len() - TAIL_END.len()] {
        return Err(format!("checksum mismatch (its bytes hash to {sha})"));
    }
    let b: BodyIn<T> =
        serde_json::from_slice(&body).map_err(|e| format!("not an envelope of {kind}: {e}"))?;
    if b.format != FORMAT || b.version != VERSION {
        return Err(format!(
            "format {:?} version {}, expected {FORMAT:?} version {VERSION}",
            b.format, b.version
        ));
    }
    if b.kind != kind {
        return Err(format!("a record of kind {:?}, expected {kind:?}", b.kind));
    }
    Ok(Record {
        kind: b.kind,
        writer: b.writer,
        payload: b.payload,
        record_sha256: sha,
    })
}

/// The record of `kind` at `at`: Valid, Missing, Corrupt (above the bound: not read) or Indeterminate.
pub fn read_record<T: DeserializeOwned>(dir: &Dir, at: &str, kind: &str) -> Read<Record<T>> {
    dir.bytes(at, MAX_BYTES as u64).and_then(|b| match b {
        Err(len) => Read::Corrupt(format!("{at}: {len} bytes, above the bound of {MAX_BYTES}")),
        Ok(bytes) => match decode(&bytes, kind) {
            Ok(r) => Read::Valid(r),
            Err(why) => Read::Corrupt(format!("{at}: {why}")),
        },
    })
}

/// Creates the record of `kind` at `at` once: true, or false when the name is taken (then read it).
pub fn create_record<T>(
    dir: &Dir,
    at: &str,
    kind: &str,
    writer: &Stamp,
    payload: &T,
) -> Result<bool>
where
    T: Serialize + DeserializeOwned + PartialEq,
{
    let bytes = encode(kind, writer, payload)?;
    let back = decode::<T>(&bytes, kind)
        .map_err(|e| eyre!("a record of kind {kind} its reader refuses: {e}"))?;
    if back.payload != *payload {
        return Err(eyre!(
            "a record of kind {kind} whose payload does not read back equal (a NaN?)"
        ));
    }
    Ok(dir.create(at, bytes.as_slice())?.is_some())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::run::fault::{Do, at, plan};

    #[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
    struct P {
        n: u64,
        s: String,
        x: f64,
    }

    fn p() -> P {
        P {
            n: 7,
            s: "é\"\\".into(),
            x: 0.1,
        }
    }

    fn stamp() -> Stamp {
        Stamp {
            run_id: "r1".into(),
            attempt: Some(2),
            slot: Some(0),
            session: None,
        }
    }

    fn run() -> (tempfile::TempDir, Dir) {
        let t = tempfile::tempdir().unwrap();
        match Dir::open(t.path()) {
            Read::Valid(d) => (t, d),
            other => panic!("{other:?}"),
        }
    }

    fn corrupt(d: &Dir, at: &str, bytes: &[u8]) -> String {
        assert!(d.create(at, bytes).unwrap().is_some());
        match read_record::<P>(d, at, "opened") {
            Read::Corrupt(why) => why,
            other => panic!("{at}: {other:?}"),
        }
    }

    #[test]
    fn k6_a_record_reads_back_with_its_stamp_and_is_created_once() {
        let (t, d) = run();
        assert!(create_record(&d, "control/x.json", "opened", &stamp(), &p()).unwrap());
        assert!(
            !create_record(&d, "control/x.json", "opened", &stamp(), &P { n: 8, ..p() }).unwrap()
        );
        let bytes = std::fs::read(t.path().join("control/x.json")).unwrap();
        assert_eq!(bytes, encode("opened", &stamp(), &p()).unwrap());
        match read_record::<P>(&d, "control/x.json", "opened") {
            Read::Valid(r) => {
                assert_eq!(
                    (r.kind.as_str(), &r.writer, &r.payload),
                    ("opened", &stamp(), &p())
                );
                let mut body = bytes[..bytes.len() - TAIL_LEN].to_vec();
                body.push(b'}');
                assert_eq!(r.record_sha256, sha256_hex(&body));
            }
            other => panic!("{other:?}"),
        }
        assert!(matches!(
            read_record::<P>(&d, "control/none.json", "opened"),
            Read::Missing
        ));
    }

    #[test]
    fn k6_damaged_or_foreign_bytes_are_corrupt() {
        let (_t, d) = run();
        let good = encode("opened", &stamp(), &p()).unwrap();
        corrupt(&d, "truncated", &good[..good.len() - 5]);
        let mut flipped = good.clone();
        let i = good.iter().position(|&b| b == b'7').unwrap();
        flipped[i] = b'8';
        assert!(corrupt(&d, "flipped", &flipped).contains("checksum"));
        let w = serde_json::to_string(&stamp()).unwrap();
        let pl = serde_json::to_string(&p()).unwrap();
        let env = |format: &str, version: u32, kind: &str, payload: &str| {
            let body = format!(
                r#"{{"format":"{format}","version":{version},"kind":"{kind}","writer":{w},"payload":{payload}}}"#
            );
            seal(body.into_bytes())
        };
        // the control: an envelope made by hand reads as the writer's own
        assert_eq!(env(FORMAT, VERSION, "opened", &pl), good);
        assert!(
            corrupt(
                &d,
                "format",
                &env("gammaloop-renorm.other", VERSION, "opened", &pl)
            )
            .contains("format")
        );
        assert!(corrupt(&d, "version", &env(FORMAT, 2, "opened", &pl)).contains("version 2"));
        assert!(corrupt(&d, "kind", &env(FORMAT, VERSION, "closed", &pl)).contains("kind"));
        assert!(
            corrupt(&d, "payload", &env(FORMAT, VERSION, "opened", "{\"n\":1}"))
                .contains("envelope")
        );
    }

    #[test]
    fn k6_above_the_bound_the_writer_refuses_and_the_reader_reads_nothing() {
        let (t, d) = run();
        let base = encode("opened", &stamp(), &String::new()).unwrap().len();
        let within = "x".repeat(MAX_BYTES - base);
        assert!(create_record(&d, "within", "opened", &stamp(), &within).unwrap());
        assert!(
            matches!(read_record::<String>(&d, "within", "opened"), Read::Valid(r) if r.payload == within)
        );
        let big = "x".repeat(MAX_BYTES - base + 1);
        assert!(encode("opened", &stamp(), &big).is_err());
        assert!(create_record(&d, "big", "opened", &stamp(), &big).is_err());
        assert!(matches!(
            read_record::<String>(&d, "big", "opened"),
            Read::Missing
        ));
        // a sound record above the bound, written by hand: Corrupt to decode, and to the reader without a read
        let body = BodyOut {
            format: FORMAT,
            version: VERSION,
            kind: "opened",
            writer: &stamp(),
            payload: &big,
        };
        let bytes = seal(serde_json::to_vec(&body).unwrap());
        assert!(
            decode::<String>(&bytes, "opened")
                .unwrap_err()
                .contains("bound")
        );
        std::fs::write(t.path().join("big"), &bytes).unwrap();
        plan(vec![at("read", 1, Do::Errno(libc::EIO))]);
        let r = read_record::<String>(&d, "big", "opened");
        plan(vec![]);
        assert!(matches!(r, Read::Corrupt(why) if why.contains("bound")));
    }

    #[test]
    fn k6_a_payload_that_does_not_read_back_equal_is_never_written() {
        let (t, d) = run();
        assert!(create_record(&d, "nan", "opened", &stamp(), &Some(f64::NAN)).is_err());
        assert!(create_record(&d, "nan", "opened", &stamp(), &f64::NAN).is_err());
        assert!(std::fs::read_dir(t.path()).unwrap().next().is_none());
    }

    #[test]
    fn k6_ten_thousand_random_finite_doubles_read_back_equal() {
        let (_t, d) = run();
        let mut s = 0x9e37_79b9_7f4a_7c15u64;
        let mut xs = Vec::with_capacity(10_000);
        while xs.len() < 10_000 {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            let x = f64::from_bits(s);
            if x.is_finite() {
                xs.push(x);
            }
        }
        assert!(create_record(&d, "xs", "floats", &stamp(), &xs).unwrap());
        match read_record::<Vec<f64>>(&d, "xs", "floats") {
            Read::Valid(r) => {
                assert_eq!(r.payload.len(), xs.len());
                assert!(
                    r.payload
                        .iter()
                        .zip(&xs)
                        .all(|(a, b)| a.to_bits() == b.to_bits())
                );
            }
            other => panic!("{other:?}"),
        }
    }
}
