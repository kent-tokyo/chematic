//! RDKit all-in-one basic-knowledge acceptance thresholds.
use super::*;

/// Check individual improper/linear terms and their combined energy.
pub(in crate::rdkit_embed) fn basic_knowledge_accepted(
    pos: &[f64],
    details: &CrystalFfDetails,
) -> bool {
    let n = pos.len() / 3;
    let field = construct_3d_improper_force_field(n, details);
    let mut total = 0.0;
    for contribution in field.contribs {
        match contribution {
            Contrib::Inversions(terms) => {
                for term in terms {
                    let [a, b, c, d] = term.idx.map(|i| pt(pos, i));
                    let cos_y = calculate_cos_y(a, b, c, d);
                    let sin2 = 1.0 - cos_y * cos_y;
                    let sin_y = if sin2 > 0.0 { sin2.sqrt() } else { 0.0 };
                    let energy = term.force_constant
                        * (term.c0 + term.c1 * sin_y + term.c2 * (2.0 * sin_y * sin_y - 1.0));
                    if !energy.is_finite() || energy > 5.0 {
                        return false;
                    }
                    total += energy;
                }
            }
            Contrib::Angles(terms) => {
                for term in terms {
                    let deviation = angle_term(angle_deg(pos, term.idx), &term);
                    let energy = term.fc * deviation * deviation;
                    if !energy.is_finite() || energy > 0.05 {
                        return false;
                    }
                    total += energy;
                }
            }
            _ => unreachable!("improper validation field contains only inversions and angles"),
        }
    }
    let centers = details.improper_atoms.len()
        + details
            .bonds_angles
            .angles
            .iter()
            .filter(|a| a[3] != 0)
            .count();
    total <= centers as f64 * 0.7
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn linear_angle_threshold_rejects_bending() {
        let mut details = CrystalFfDetails::default();
        details.bonds_angles.angles.push([0, 1, 2, 1]);
        assert!(basic_knowledge_accepted(
            &[-1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0],
            &details
        ));
        assert!(!basic_knowledge_accepted(
            &[-1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0],
            &details
        ));
    }
}
