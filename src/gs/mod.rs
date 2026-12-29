pub mod format;
pub mod math;
pub mod methods;
pub mod solver;
pub mod svg;

use crate::gs::methods::{DesignLookSizes, FixedStudyResult};
use crate::gs::solver::{BoundarySpec, Direction, SolvedBounds};
use crate::mata::{ext_missing, MISSING};
use crate::matrix::StataMatrix;

#[derive(Clone, Debug, Default)]
pub struct GsReturnBundle {
    pub scalars: Vec<(String, f64)>,
    pub locals: Vec<(String, String)>,
    pub matrices: Vec<(String, StataMatrix)>,
}

pub fn parse_boundary_spec(raw: &str) -> Result<BoundarySpec, String> {
    let s = raw.trim();
    let (name, arg_opt) = if let Some(open) = s.find('(') {
        let close = s.rfind(')').ok_or_else(|| format!("Unclosed boundary spec: {s}"))?;
        let inner = s[open + 1..close].trim();
        let param_str = inner.split(',').next().unwrap_or("").trim();
        let v: f64 = param_str.parse().map_err(|_| format!("Invalid parameter in {s}"))?;
        if !v.is_finite() {
            return Err(format!("Invalid parameter in {s}"));
        }
        (s[..open].trim().to_ascii_lowercase(), Some(v))
    } else {
        (s.to_ascii_lowercase(), None)
    };
    match (name.as_str(), arg_opt) {
        (n, None) if "pocock".starts_with(n) && n.len() >= 3 => Ok(BoundarySpec::Pocock),
        (n, None) if "obfleming".starts_with(n) && n.len() >= 3 => Ok(BoundarySpec::ObFleming),
        (n, Some(d)) if n == "wt" || ("wtsiatis".starts_with(n) && n.len() >= 2) => {
            if !(-10.0..=0.7).contains(&d) {
                return Err("wtsiatis() parameter must be in [-10, 0.7]".to_string());
            }
            Ok(BoundarySpec::WTsiatis(d))
        }
        (n, None) if "errobfleming".starts_with(n) && n.len() >= 5 => Ok(BoundarySpec::ErrObFleming),
        (n, None) if "errpocock".starts_with(n) && n.len() >= 6 => Ok(BoundarySpec::ErrPocock),
        (n, Some(r)) if "kdemets".starts_with(n) && n.len() >= 2 => {
            if !(r > 0.0 && r <= 10.0) {
                return Err("kdemets() parameter must be in (0, 10]".to_string());
            }
            Ok(BoundarySpec::KDeMets(r))
        }
        (n, Some(g)) if "hsdecani".starts_with(n) && n.len() >= 3 => {
            if !(-30.0..=3.0).contains(&g) {
                return Err("hsdecani() parameter must be in [-30, 3]".to_string());
            }
            Ok(BoundarySpec::HsDeCani(g))
        }
        _ => Err(format!("Unknown boundary specification: {s}")),
    }
}

fn make_col_matrix(vals: Vec<f64>, row_names: Vec<String>, col_name: &str) -> StataMatrix {
    let rows = vals.len();
    StataMatrix {
        rows,
        cols: 1,
        data: vals,
        row_names,
        row_eqs: vec!["_".to_string(); rows],
        col_names: vec![col_name.to_string()],
        col_eqs: vec!["_".to_string()],
    }
}

pub fn build_return_bundle(
    cmd: &str,
    bounds: &SolvedBounds,
    design: Option<(&FixedStudyResult, &DesignLookSizes, bool)>,
) -> GsReturnBundle {
    let mut b = GsReturnBundle::default();
    let k = bounds.t.len();
    let stop = bounds.stop_code();
    let onesided = if bounds.direction.is_two_sided() { 0.0 } else { 1.0 };

    b.locals.push(("cmd".into(), cmd.into()));
    b.locals.push(("direction".into(), bounds.direction.as_stata_str().into()));
    if let Some(es) = bounds.eff_spec {
        b.locals.push(("effbnd".into(), es.canonical_name().into()));
        if let Some(p) = es.param() {
            b.scalars.push(("effparam".into(), p));
        }
    }
    if let Some(fs) = bounds.fut_spec {
        b.locals.push(("futbnd".into(), fs.canonical_name().into()));
        if let Some(p) = fs.param() {
            b.scalars.push(("futparam".into(), p));
        }
    }

    b.scalars.extend([
        ("alpha".into(), bounds.alpha),
        ("beta".into(), 1.0 - bounds.power),
        ("power".into(), bounds.power),
        ("nlooks".into(), k as f64),
        ("stop".into(), stop as f64),
        ("onesided".into(), onesided),
        ("binding".into(), if bounds.binding { 1.0 } else { 0.0 }),
        ("info_ratio".into(), bounds.info_ratio),
        ("z_fixed".into(), bounds.z_fixed),
    ]);

    let row_names: Vec<String> = (1..=k).map(|i| format!("Look {i}")).collect();
    b.matrices.push((
        "info_frac".into(),
        make_col_matrix(bounds.t.clone(), row_names.clone(), "Info_frac"),
    ));

    // r(bounds): 2-sided => 2 cols (stop==1) or 4 cols (stop==0/2); 1-sided => 1 col (stop==1) or 2 cols (stop==0/2).
    // Extended missing .z (code 26) encodes unscheduled interim efficacy looks in stop == 0.
    let miss_z = ext_missing(26);
    let sign = if matches!(bounds.direction, Direction::Lower) { -1.0 } else { 1.0 };
    let two = bounds.direction.is_two_sided();
    let bnd_cols = match (two, stop) {
        (true, 1) => 2,
        (true, _) => 4,
        (false, 1) => 1,
        (false, _) => 2,
    };
    let mut bnd_data = Vec::with_capacity(k * bnd_cols);
    for i in 0..k {
        if two {
            match bounds.eff_upper[i] {
                Some(ev) => bnd_data.extend([-ev, ev]),
                None => bnd_data.extend([miss_z, miss_z]),
            }
            if stop != 1 {
                match bounds.fut_upper[i] {
                    Some(fv) => bnd_data.extend([-fv, fv]),
                    None => bnd_data.extend([MISSING, MISSING]),
                }
            }
        } else {
            match bounds.eff_upper[i] {
                Some(ev) => bnd_data.push(sign * ev),
                None => bnd_data.push(miss_z),
            }
            if stop != 1 {
                match bounds.fut_upper[i] {
                    Some(fv) => bnd_data.push(sign * fv),
                    None => bnd_data.push(MISSING),
                }
            }
        }
    }
    b.matrices.push((
        "bounds".into(),
        StataMatrix {
            rows: k,
            cols: bnd_cols,
            data: bnd_data,
            row_names: row_names.clone(),
            row_eqs: vec!["_".to_string(); k],
            col_names: (1..=bnd_cols).map(|j| format!("b{j}")).collect(),
            col_eqs: vec!["_".to_string(); bnd_cols],
        },
    ));

    // Nonbinding futility stores r(aspent_fstop) + r(aspent_nofstop); otherwise r(aspent).
    if bounds.fut_spec.is_some() && !bounds.binding {
        b.matrices.push((
            "aspent_fstop".into(),
            make_col_matrix(bounds.aspent_fstop.clone(), row_names.clone(), "aspent"),
        ));
        b.matrices.push((
            "aspent_nofstop".into(),
            make_col_matrix(bounds.aspent_nofstop.clone(), row_names.clone(), "aspent"),
        ));
    } else {
        let v = if bounds.binding {
            &bounds.aspent_fstop
        } else {
            &bounds.aspent_nofstop
        };
        b.matrices.push((
            "aspent".into(),
            make_col_matrix(v.clone(), row_names.clone(), "aspent"),
        ));
    }
    if let Some(ref bs) = bounds.bspent {
        b.matrices.push((
            "bspent".into(),
            make_col_matrix(bs.clone(), row_names.clone(), "bspent"),
        ));
    }

    if let Some((fixed, sizes, nfractional)) = design {
        b.locals.push(("method".into(), fixed.method.clone()));
        b.locals.extend(fixed.extra_locals.clone());
        b.scalars.extend(fixed.extra_scalars.clone());
        b.scalars.extend([
            ("nfractional".into(), if nfractional { 1.0 } else { 0.0 }),
            ("ESS0".into(), sizes.ess0),
            ("ESS1".into(), sizes.ess1),
            ("power_a".into(), sizes.power_a),
            ("N_fixed".into(), fixed.n_fixed_disp),
            ("N_fixedfrac".into(), fixed.n_fixed_frac),
            ("N_max".into(), sizes.n_max),
        ]);
        if let (Some(n1m), Some(n2m)) = (sizes.n1_max, sizes.n2_max) {
            b.scalars.push(("N1_max".into(), n1m));
            b.scalars.push(("N2_max".into(), n2m));
        }
        if let (Some(ef), Some(eff), Some(em)) = (fixed.e_fixed_disp, fixed.e_fixed_frac, sizes.e_max) {
            b.scalars.push(("E_fixed".into(), ef));
            b.scalars.push(("Efrac_fixed".into(), eff));
            b.scalars.push(("E_max".into(), em));
        }
        b.matrices.push((
            "design".into(),
            make_col_matrix(sizes.look_n.clone(), row_names.clone(), "N"),
        ));
        b.matrices.push((
            "sampsize".into(),
            make_col_matrix(sizes.look_n.clone(), row_names, "N"),
        ));
    }
    b
}
