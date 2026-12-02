// A prepared traversal has fixed atom, branch and ring-number text. Direct
// E/Z plans change only the bond tokens and the ring occurrence carrying them.
#[derive(Clone, Copy)]
struct BondEvent {
    start: usize,
    end: usize,
    bond: BondIdx,
    from: AtomIdx,
    to: AtomIdx,
    ring_open: Option<bool>,
}

struct BondTemplate {
    text: String,
    events: Vec<BondEvent>,
}

impl<'a> CanonicalWriter<'a> {
    fn record_bond_event(
        &mut self,
        bond: BondIdx,
        from: AtomIdx,
        to: AtomIdx,
        ring_open: Option<bool>,
        token: Option<&str>,
    ) {
        if let Some(events) = &mut self.bond_trace {
            let start = self.out.len();
            events.push(BondEvent {
                start,
                end: start + token.map_or(0, str::len),
                bond,
                from,
                to,
                ring_open,
            });
        }
    }

    fn serialize_bond_template(mut self) -> BondTemplate {
        self.bond_trace = Some(Vec::new());
        self.serialize_fragments();
        BondTemplate {
            text: self.out,
            events: self.bond_trace.take().expect("bond trace initialized"),
        }
    }

    fn template_bond_token(&mut self, event: BondEvent) -> Option<&'static str> {
        let order = match event.ring_open {
            Some(is_open) if is_open == self.ring_marker_is_permitted_on_close(event.bond) => {
                match self.effective_order(event.bond) {
                    BondOrder::Up | BondOrder::Down => {
                        Self::plain_order(self.mol.bond(event.bond).order)
                    }
                    other => other,
                }
            }
            _ => {
                let normalized = self.normalize_ez(event.bond, event.from);
                Self::reorient_for_write(
                    self.raw_direction_anchor(event.bond),
                    event.from,
                    normalized,
                )
            }
        };
        let order = self.suppress_lone_marker(event.bond, order);
        (!self.bond_is_implicit(event.from, event.to, order))
            .then(|| bond_token_from(self.mol, event.bond, order, event.from))
    }

    fn render_bond_template(&mut self, template: &BondTemplate) -> String {
        let mut out = String::with_capacity(template.text.len());
        let mut cursor = 0;
        for &event in &template.events {
            out.push_str(&template.text[cursor..event.start]);
            if let Some(token) = self.template_bond_token(event) {
                out.push_str(token);
            }
            cursor = event.end;
        }
        out.push_str(&template.text[cursor..]);
        out
    }
}
