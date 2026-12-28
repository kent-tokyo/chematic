use super::*;

pub(super) fn included(c: &Component, r: &Rule) -> (Truth, bool) {
    match &r.target {
        Target::Group { id } => {
            let states: Vec<_> = c
                .memberships
                .iter()
                .filter(|m| &m.group_id == id)
                .map(|m| m.state)
                .collect();
            let (state, conflict) = consensus(&states);
            if state == Truth::Yes {
                (form_scope(c.form, &r.forms), conflict)
            } else {
                (state, conflict)
            }
        }
        Target::Cas { cas } => {
            if c.cas.as_ref() == Some(cas) {
                return (form_scope(c.form, &r.forms), false);
            }
            let states: Vec<_> = c
                .relationships
                .iter()
                .filter(|v| &v.parent_cas == cas && r.forms.contains(&v.form))
                .map(|v| v.state)
                .collect();
            if c.form != Form::Unknown
                && c.relationships
                    .iter()
                    .any(|v| &v.parent_cas == cas && v.state == Truth::Yes && v.form != c.form)
            {
                return (Truth::Unknown, true);
            }
            if !states.is_empty() {
                return consensus(&states);
            }
            // Unconfirmed salt/hydrate/isomer relationships cannot be excluded by CAS mismatch.
            if c.cas.is_none()
                || c.form == Form::Unknown
                || r.forms.iter().any(|f| *f != Form::Parent)
            {
                (Truth::Unknown, false)
            } else {
                (Truth::No, false)
            }
        }
    }
}
fn form_scope(f: Form, forms: &[Form]) -> Truth {
    if f == Form::Unknown {
        Truth::Unknown
    } else if forms.contains(&f) {
        Truth::Yes
    } else {
        Truth::No
    }
}
pub(super) fn consensus(states: &[Truth]) -> (Truth, bool) {
    let yes = states.contains(&Truth::Yes);
    let no = states.contains(&Truth::No);
    if yes && no {
        (Truth::Unknown, true)
    } else if states.is_empty() || states.contains(&Truth::Unknown) {
        (Truth::Unknown, false)
    } else if yes {
        (Truth::Yes, false)
    } else {
        (Truth::No, false)
    }
}
