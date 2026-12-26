//! The order-2 store's header holds the PINNED native header bytes; the producer union (`producer_offsets`) is the
//! PRODUCER REPORT's, read back by `order_l::producer_offsets` with all its checks. `order_l::step_provenance` makes
//! both records from the step's one header object and refuses a header member outside the pinned list.

use feynkit_renorm::mu_ladder::binding::STATED_LIMIT;
use feynkit_renorm::mu_ladder::order_l::{STORE_HEADER_MEMBERS, producer_offsets, step_provenance};
use feynkit_renorm::spec::Model;
use feynkit_renorm::store::OrderStore;
use serde_json::{Value, json};

/// The first 18 lines of an order-2 store, byte for byte.
const PINNED_HEADER: &str = r#"{
 "header": {
  "format": "feynkit-renorm-store/2",
  "provenance": {
   "final": true,
   "limit": "The pin is the acceptance. This entry does not establish that the run finished, that the verdict is the run's latest, or that the run's working files agree with each other; that is established when the pin is written.",
   "lower_producer_pin": "1111111111111111111111111111111111111111111111111111111111111111",
   "lower_store_binding": "gate verdict",
   "note": "the lower store's producer was bound by a gate verdict",
   "records_binding_pin": "2222222222222222222222222222222222222222222222222222222222222222",
   "sampling": {
    "default": true,
    "first_prime": 2146435201,
    "prime_offset": 0,
    "seed": 0
   }
  },
  "model": "sm_one_family",
"#;

/// The header object `order_step` builds from its inputs: the lower producer bound by a gate verdict and final, the
/// records' binding pin of the verdict, the stated limit, the default sampling.
fn r_header() -> Value {
    json!({"final": true, "lower_store_binding": "gate verdict",
        "note": "the lower store's producer was bound by a gate verdict",
        "lower_producer_pin": "1111111111111111111111111111111111111111111111111111111111111111",
        "records_binding_pin": "2222222222222222222222222222222222222222222222222222222222222222",
        "limit": STATED_LIMIT,
        "sampling": {"seed": 0, "prime_offset": 0, "first_prime": 2_146_435_201_u64, "default": true}})
}

#[test]
fn the_store_header_holds_the_pinned_native_bytes_and_no_producer_union() {
    let (header, report) = step_provenance(r_header(), &[0]).unwrap();
    assert!(header.get("producer_offsets").is_none(), "{header}");
    let model = Model::builtin("sm_one_family").unwrap();
    let mut store = OrderStore::new(model.name(), 2).unwrap();
    store.set_provenance(header);
    let text = store.to_native_json().unwrap();
    let head: String = text.lines().take(18).map(|l| format!("{l}\n")).collect();
    assert_eq!(head, PINNED_HEADER, "the header bytes of the pinned store");
    // the producer report carries the union, and its reader reads it
    assert_eq!(report["producer_offsets"], json!([0]));
    let r = json!({"order": 2, "provenance": report});
    assert_eq!(producer_offsets(&r).unwrap(), vec![0]);
}

#[test]
fn a_header_holding_the_producer_union_or_an_unlisted_member_is_refused() {
    for member in ["producer_offsets", "producer_fields", "inputs_allow_final"] {
        let mut h = r_header();
        h[member] = json!([0]);
        let e = step_provenance(h, &[0]).unwrap_err();
        assert!(
            e.starts_with("StoreHeaderMember") && e.contains(member),
            "{member}: {e}"
        );
    }
    let e = step_provenance(json!([0]), &[0]).unwrap_err();
    assert!(e.starts_with("StoreHeaderMember"), "{e}");
    // every listed member is admitted (the control)
    let mut h = r_header();
    h["records_binding"] = json!("gate verdict");
    for m in STORE_HEADER_MEMBERS {
        assert!(h.get(m).is_some(), "{m}");
    }
    assert!(step_provenance(h, &[0]).is_ok());
}

#[test]
fn a_producer_report_without_the_union_is_refused() {
    let (_, report) = step_provenance(r_header(), &[0]).unwrap();
    // order 3: the union is the only statement of the chain
    let mut r = json!({"order": 3, "provenance": report});
    assert_eq!(producer_offsets(&r).unwrap(), vec![0], "the control");
    r["provenance"]
        .as_object_mut()
        .unwrap()
        .remove("producer_offsets");
    let e = producer_offsets(&r).unwrap_err();
    assert!(
        e.starts_with("ProducerFieldsMissing") && e.contains("provenance.producer_offsets"),
        "{e}"
    );
    // order 2: without the union and without the statement of the older form (its lower producer's offset)
    let (_, report) = step_provenance(r_header(), &[0]).unwrap();
    let mut r = json!({"order": 2, "provenance": report, "lower_store": {"provenance": {}}});
    r["provenance"]
        .as_object_mut()
        .unwrap()
        .remove("producer_offsets");
    let e = producer_offsets(&r).unwrap_err();
    assert!(
        e.starts_with("ProducerFieldsMissing") && e.contains("its lower producer's offset"),
        "{e}"
    );
}
