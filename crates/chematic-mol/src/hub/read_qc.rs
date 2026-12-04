//! Hub readers for quantum-chemistry program outputs. Each returns one
//! structure per geometry, reduced to the last one unless every frame was
//! asked for ([`super::HubFrames`]).

use super::graph::arrays;
use super::read::{coordinate_structure, select};
use super::{HubOptions, HubStructure};

fn tag(s: &mut HubStructure, program: &str, version: Option<&String>) {
    s.properties.push(("program".into(), program.into()));
    if let Some(v) = version {
        s.properties.push(("program_version".into(), v.clone()));
    }
}

fn charged(
    mut frames: Vec<HubStructure>,
    charge: Option<i32>,
    multiplicity: Option<u32>,
) -> Vec<HubStructure> {
    for s in &mut frames {
        s.charge = s.charge.or(charge);
        s.multiplicity = s.multiplicity.or(multiplicity);
    }
    frames
}

pub(super) fn read(id: &str, text: &str, o: &HubOptions) -> Result<Vec<HubStructure>, String> {
    let frames = match id {
        "g09" => {
            let r = crate::parse_gaussian_log(text).map_err(|e| e.to_string())?;
            let mut s = coordinate_structure(&r.mol, arrays(&r.coords), String::new());
            s.energy_hartree = r.scf_energy;
            tag(&mut s, "Gaussian", None);
            vec![s]
        }
        "orca" => {
            let r = crate::parse_orca_output(text).map_err(|e| e.to_string())?;
            let n = r.trajectory.len();
            let mut frames: Vec<HubStructure> = r
                .trajectory
                .iter()
                .map(|f| {
                    let mut s = coordinate_structure(&f.mol, arrays(&f.coords), String::new());
                    tag(&mut s, "ORCA", None);
                    s
                })
                .collect();
            if let Some(last) = frames.last_mut()
                && n > 0
            {
                last.energy_hartree = r.final_energy_hartree;
            }
            charged(frames, r.charge, r.multiplicity)
        }
        "gamout" => {
            let r = crate::parse_gamess_output(text).map_err(|e| e.to_string())?;
            let frames = r
                .frames
                .iter()
                .map(|f| {
                    let mut s =
                        HubStructure::from_atoms(&r.elements, f.positions.clone(), String::new());
                    s.energy_hartree = f.energy;
                    tag(&mut s, &r.program, r.version.as_ref());
                    s
                })
                .collect();
            charged(frames, r.charge, r.multiplicity)
        }
        "qcout" => {
            let r = crate::parse_qchem_output(text).map_err(|e| e.to_string())?;
            let frames = r
                .frames
                .iter()
                .map(|f| {
                    let mut s =
                        HubStructure::from_atoms(&f.elements, f.positions.clone(), String::new());
                    s.energy_hartree = f.energy;
                    tag(&mut s, "Q-Chem", r.version.as_ref());
                    s
                })
                .collect();
            charged(frames, r.charge, r.multiplicity)
        }
        other => return read_more_programs(other, text, o),
    };
    Ok(select(frames, o))
}

fn read_more_programs(id: &str, text: &str, o: &HubOptions) -> Result<Vec<HubStructure>, String> {
    let frames = match id {
        "nwo" => {
            let r = crate::parse_nwchem_output(text).map_err(|e| e.to_string())?;
            let mut frames = Vec::with_capacity(r.frames.len());
            for f in &r.frames {
                // Ghost/dummy centers (`bq`, `X`) have no element: keep them as
                // dummy atoms.
                let mut s = HubStructure {
                    title: f.name.clone(),
                    atomic_numbers: f
                        .elements
                        .iter()
                        .map(|e| e.map_or(0, |e| e.atomic_number()))
                        .collect(),
                    positions: Some(f.positions.clone()),
                    energy_hartree: f.energy,
                    ..HubStructure::default()
                };
                tag(&mut s, "NWChem", r.version.as_ref());
                frames.push(s);
            }
            charged(frames, r.charge, r.multiplicity)
        }
        "mpo" => {
            let r = crate::parse_molpro_output(text).map_err(|e| e.to_string())?;
            let frames = r
                .frames
                .iter()
                .map(|f| {
                    let mut s =
                        HubStructure::from_atoms(&f.elements, f.positions.clone(), String::new());
                    s.energy_hartree = f.energy;
                    tag(&mut s, "Molpro", r.version.as_ref());
                    s
                })
                .collect();
            charged(frames, r.charge, r.multiplicity)
        }
        "jout" => {
            let r = crate::parse_jaguar_output(text).map_err(|e| e.to_string())?;
            let frames = r
                .frames
                .iter()
                .map(|f| {
                    let mut s =
                        HubStructure::from_atoms(&f.elements, f.positions.clone(), String::new());
                    s.energy_hartree = f.energy;
                    tag(&mut s, "Jaguar", r.version.as_ref());
                    s
                })
                .collect();
            charged(frames, r.charge, r.multiplicity)
        }
        "adfout" => {
            let r = crate::parse_adf_output(text).map_err(|e| e.to_string())?;
            let frames = r
                .frames
                .iter()
                .map(|f| {
                    let mut s =
                        HubStructure::from_atoms(&r.elements, f.positions.clone(), String::new());
                    tag(&mut s, "ADF", r.version.as_ref());
                    s
                })
                .collect();
            charged(frames, r.charge, r.multiplicity)
        }
        "castep" => {
            let r = crate::parse_castep_output(text).map_err(|e| e.to_string())?;
            r.runs
                .iter()
                .flat_map(|run| {
                    run.frames.iter().map(move |f| {
                        let mut s = HubStructure::from_atoms(
                            &f.elements,
                            f.positions.clone(),
                            String::new(),
                        );
                        s.cell = Some(f.cell);
                        tag(&mut s, "CASTEP", run.version.as_ref());
                        s
                    })
                })
                .collect()
        }
        "pwscf" => {
            let r = crate::parse_pwscf_output(text).map_err(|e| e.to_string())?;
            r.runs
                .iter()
                .flat_map(|run| {
                    run.frames.iter().map(move |f| {
                        let mut s = HubStructure::from_atoms(
                            &f.elements,
                            f.positions.clone(),
                            String::new(),
                        );
                        s.cell = Some(f.cell);
                        s.energy_hartree = f.energy_ry.map(|e| e / 2.0);
                        tag(&mut s, "Quantum ESPRESSO", run.version.as_ref());
                        s
                    })
                })
                .collect()
        }
        "log" => {
            let program = super::hub_detect_output_program(text)
                .ok_or("not a recognized program output".to_string())?;
            return read(program, text, o);
        }
        other => return Err(format!("no reader for '{other}'")),
    };
    Ok(select(frames, o))
}
