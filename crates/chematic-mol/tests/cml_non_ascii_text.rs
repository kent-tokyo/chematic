//! Non-ASCII text next to the word `molecule` in a CML file.

use chematic_mol::hub::{HubOptions, hub_read};

#[test]
fn text_before_molecule_may_be_non_ascii() {
    for text in [
        "<cml>a\u{3042}molecule <reaction/></cml>",
        "<cml>\u{e9}molecule</cml>",
    ] {
        let _ = hub_read("cml", text, &HubOptions::default());
    }
}
