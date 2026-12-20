use std::sync::LazyLock;

use crate::utils::vakint_macros::vk_parse;
use ahash::HashMap;
use symbolica::{atom::Atom, id::Condition};

#[rustfmt::skip]
pub static DIRECT_SUBSTITUTIONS: LazyLock<HashMap<Atom, (Atom, symbolica::id::Condition<symbolica::id::PatternRestriction>)>> = LazyLock::new(|| {
    HashMap::<Atom, (Atom, symbolica::id::Condition<symbolica::id::PatternRestriction>)>::from_iter([
            ( vk_parse!("miD6").unwrap(), ( vk_parse!(crate::data_assets::MATAD_NUMERICS_0000.text().unwrap().as_ref()).unwrap(), Condition::default() ) ),
            ( vk_parse!("miT111").unwrap(), ( vk_parse!(crate::data_assets::MATAD_NUMERICS_0001.text().unwrap().as_ref()).unwrap(), Condition::default() ) ),
            ( vk_parse!("miD5").unwrap(), ( vk_parse!(crate::data_assets::MATAD_NUMERICS_0002.text().unwrap().as_ref()).unwrap(), Condition::default() ) ),
            ( vk_parse!("miBN").unwrap(), ( vk_parse!(crate::data_assets::MATAD_NUMERICS_0003.text().unwrap().as_ref()).unwrap(), Condition::default() ) ),
            ( vk_parse!("miD4").unwrap(), ( vk_parse!(crate::data_assets::MATAD_NUMERICS_0004.text().unwrap().as_ref()).unwrap(), Condition::default() ) ),
            ( vk_parse!("miD3").unwrap(), ( vk_parse!(crate::data_assets::MATAD_NUMERICS_0005.text().unwrap().as_ref()).unwrap(), Condition::default() ) ),
            ( vk_parse!("miDM").unwrap(), ( vk_parse!(crate::data_assets::MATAD_NUMERICS_0006.text().unwrap().as_ref()).unwrap(), Condition::default() ) ),
            ( vk_parse!("miDN").unwrap(), ( vk_parse!(crate::data_assets::MATAD_NUMERICS_0007.text().unwrap().as_ref()).unwrap(), Condition::default() ) ),
            ( vk_parse!("miE3").unwrap(), ( vk_parse!(crate::data_assets::MATAD_NUMERICS_0008.text().unwrap().as_ref()).unwrap(), Condition::default() ) ),
            ( vk_parse!("miBN1").unwrap(), ( vk_parse!(crate::data_assets::MATAD_NUMERICS_0009.text().unwrap().as_ref()).unwrap(), Condition::default() ) ),
        ])
});
