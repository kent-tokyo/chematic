use crate::{Basis, Document, Error};
use chematic_regulatory::mixture as m;

impl Document {
    /// Export composition for subsequent explicit scope/exemption review.
    /// No group memberships, derivative relationships or Boolean facts are inferred.
    pub fn mixture_input(&self) -> Result<m::Mixture, Error> {
        if !self.validate().consistent {
            return Err(Error(
                "resolve SDS consistency errors before exporting composition".into(),
            ));
        }
        let mut components = Vec::new();
        for c in &self.composition.components {
            let min = crate::concentration::decimal(c.concentration.min)
                .map_err(Error)?
                .parse()?;
            let max = crate::concentration::decimal(c.concentration.max)
                .map_err(Error)?
                .parse()?;
            let basis = match c.concentration.basis {
                Basis::MassPercent => m::Basis::MassPercent,
                Basis::VolumePercent => m::Basis::VolumePercent,
                Basis::MolePercent => m::Basis::MolePercent,
            };
            components.push(m::Component {
                id: c.id.clone(),
                name: c.name.clone(),
                cas: c.cas.clone(),
                form: m::Form::Unknown,
                concentration: Some(m::Interval { min, max }),
                basis,
                memberships: Vec::new(),
                relationships: Vec::new(),
                conversions: Vec::new(),
                references: c
                    .references
                    .iter()
                    .map(|r| m::Evidence {
                        source_id: r.source_id.clone(),
                        locator: r.locator.clone(),
                    })
                    .collect(),
            });
        }
        Ok(m::Mixture {
            id: self.id.clone(),
            as_of: self.issued_on.clone(),
            composition_complete: self.composition.complete,
            components,
            facts: Vec::new(),
            sources: self.sources.clone(),
        })
    }
}
