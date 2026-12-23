use super::*;

#[test]
fn qr_solves_exact_linear_system() {
    let a = vec![
        vec![1.0, 1.0],
        vec![2.0, 1.0],
        vec![3.0, 1.0],
        vec![4.0, 1.0],
    ];
    let y = vec![5.0, 8.0, 11.0, 14.0];
    let (coefs, _, rank) = solve_ols_qr(a, y);
    assert_eq!(rank, 2);
    assert!((coefs[0] - 3.0).abs() < 1e-12);
    assert!((coefs[1] - 2.0).abs() < 1e-12);
}

#[test]
fn qr_omits_interleaved_collinear_columns_cleanly() {
    // Column 2 = col 0 + col 1 (collinear), followed by independent col 3 and constant col 4.
    // True model: y = 2*x1 - 1.5*x2 + 0*collinear + 4*x3 + 5
    let rows = [
        (1.0, 2.0, 0.5),
        (2.0, 1.0, 1.5),
        (3.0, 4.0, -1.0),
        (4.0, 2.0, 2.0),
        (5.0, 5.0, 0.0),
        (6.0, 1.0, -2.0),
    ];
    let a: Vec<Vec<f64>> = rows
        .iter()
        .map(|&(x1, x2, x3)| vec![x1, x2, x1 + x2, x3, 1.0])
        .collect();
    let y: Vec<f64> = rows
        .iter()
        .map(|&(x1, x2, x3)| 2.0 * x1 - 1.5 * x2 + 4.0 * x3 + 5.0)
        .collect();
    let (coefs, r_mat, rank) = solve_ols_qr(a, y);
    assert_eq!(rank, 4);
    assert!((coefs[0] - 2.0).abs() < 1e-11);
    assert!((coefs[1] - (-1.5)).abs() < 1e-11);
    assert_eq!(coefs[2], 0.0);
    assert!((coefs[3] - 4.0).abs() < 1e-11);
    assert!((coefs[4] - 5.0).abs() < 1e-11);

    let xtx_inv = compute_xtx_inv(&r_mat, 5);
    for (i, row) in xtx_inv.iter().enumerate() {
        assert_eq!(xtx_inv[2][i], 0.0);
        assert_eq!(row[2], 0.0);
    }
    assert!(xtx_inv[3][3] > 0.0);
    assert!(xtx_inv[4][4] > 0.0);
}

#[test]
fn distribution_functions_match_known_quantiles() {
    assert!((normal_cdf(0.0) - 0.5).abs() < 1e-7);
    assert!((normal_cdf(1.95996398454) - 0.975).abs() < 1e-6);
    assert!((normal_inv_cdf(0.975) - 1.95996398454).abs() < 1e-6);
    // chi2(1) at 3.841459 has p ≈ 0.05
    assert!((chi2_sf(3.841459, 1.0) - 0.05).abs() < 1e-5);
    // t(10) at 2.228139 has two-sided p ≈ 0.05
    assert!((t_two_sided_p(2.228139, 10.0) - 0.05).abs() < 1e-5);
    assert!((t_inv_two_sided(0.05, 10.0) - 2.228139).abs() < 1e-4);
    // F(2, 20) at 3.492828 has p ≈ 0.05
    assert!((f_sf(3.492828, 2.0, 20.0) - 0.05).abs() < 1e-5);
}
