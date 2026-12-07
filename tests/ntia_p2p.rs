// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Óscar García Amor <ogarcia@connectical.com>

//! Point-to-point mode against NTIA's own C++.
//!
//! `fixtures/ntia_p2p.csv` holds over a thousand point-to-point cases, over
//! synthetic terrain profiles, run through NTIA's reference ITM v1.4 compiled
//! with g++, with the results printed to 17 significant digits: enough to
//! tell every bit. The README says how it was made. `fixtures/ntia_pfls.csv`
//! holds the terrain profiles of NTIA's own five point-to-point cases.

use longley_rice::{
    Climate, Error, P2pParams, Polarization, PropagationMode, Variability, VariabilityMode,
    Warnings, p2p_cr, p2p_tls,
};

/// What the reference gave for a case: an error code, or a loss with its
/// warnings, propagation mode and terrain irregularity.
enum Expected {
    Error(i32),
    Loss(f64, u32, i32, f64),
}

struct Case {
    line: usize,
    kind: char,
    h_tx: f64,
    h_rx: f64,
    climate: i32,
    n_0: f64,
    f_mhz: f64,
    pol: i32,
    epsilon: f64,
    sigma: f64,
    mdvar: i32,
    p: [f64; 3],
    xi: f64,
    profile: Vec<f64>,
    expected: Expected,
}

fn cases() -> Vec<Case> {
    include_str!("fixtures/ntia_p2p.csv")
        .lines()
        .enumerate()
        .filter(|(_, line)| !line.starts_with('#') && !line.starts_with("kind"))
        .map(|(i, line)| {
            let v: Vec<&str> = line.split(',').collect();
            assert_eq!(v.len(), 20, "line {}", i + 1);
            let f = |i: usize| v[i].parse::<f64>().unwrap();
            let n = |i: usize| v[i].parse::<i32>().unwrap();
            let rtn = n(14);
            Case {
                line: i + 1,
                kind: v[0].chars().next().unwrap(),
                h_tx: f(1),
                h_rx: f(2),
                climate: n(3),
                n_0: f(4),
                f_mhz: f(5),
                pol: n(6),
                epsilon: f(7),
                sigma: f(8),
                mdvar: n(9),
                p: [f(10), f(11), f(12)],
                xi: f(13),
                profile: v[19].split(' ').map(|z| z.parse().unwrap()).collect(),
                expected: if rtn > 1 {
                    Expected::Error(rtn)
                } else {
                    Expected::Loss(f(16), v[15].parse().unwrap(), n(17), f(18))
                },
            }
        })
        .collect()
}

/// Runs a case the way NTIA's integer interface would take it: codes that do
/// not convert are the error the reference returns for them.
fn run(c: &Case) -> Result<longley_rice::Loss, Error> {
    let params = P2pParams {
        tx_height_m: c.h_tx,
        rx_height_m: c.h_rx,
        profile: &c.profile,
        resolution_m: c.xi,
        climate: Climate::try_from(c.climate)?,
        n_0: c.n_0,
        frequency_mhz: c.f_mhz,
        polarization: Polarization::try_from(c.pol)?,
        epsilon: c.epsilon,
        sigma: c.sigma,
        variability: Variability::try_from(c.mdvar)?,
    };
    match c.kind {
        'P' => p2p_tls(&params, c.p[0], c.p[1], c.p[2]),
        _ => p2p_cr(&params, c.p[0], c.p[1]),
    }
}

fn mode_code(mode: PropagationMode) -> i32 {
    mode as i32
}

#[test]
fn matches_ntia_reference() {
    let cases = cases();
    assert!(cases.len() > 1200);
    let (mut max_diff, mut worst, mut identical, mut losses, mut errors) = (0.0_f64, 0, 0, 0, 0);
    let mut delta_h_identical = 0;
    for c in &cases {
        match (run(c), &c.expected) {
            (Err(error), Expected::Error(code)) => {
                assert_eq!(error.code(), *code, "line {}", c.line);
                errors += 1;
            }
            (Ok(loss), Expected::Loss(db, warnings, mode, delta_h)) => {
                assert_eq!(loss.warnings.bits(), *warnings, "line {}", c.line);
                assert_eq!(mode_code(loss.intermediate.mode), *mode, "line {}", c.line);
                let got_delta_h = loss.intermediate.delta_h_m;
                assert!(
                    (got_delta_h - delta_h).abs() <= 1e-10 * delta_h.abs().max(1.0),
                    "line {}: delta_h {got_delta_h} vs {delta_h}",
                    c.line
                );
                if got_delta_h.to_bits() == delta_h.to_bits() {
                    delta_h_identical += 1;
                }
                let diff = (loss.loss_db - db).abs();
                if diff > max_diff {
                    max_diff = diff;
                    worst = c.line;
                }
                if loss.loss_db.to_bits() == db.to_bits() {
                    identical += 1;
                }
                losses += 1;
            }
            (got, _) => panic!("line {}: got {got:?}", c.line),
        }
    }
    println!(
        "{losses} losses ({identical} bit-identical, max |diff| {max_diff:e} dB at line {worst}; \
         {delta_h_identical} delta_h bit-identical), {errors} errors"
    );
    assert!(
        max_diff <= 1e-10,
        "max difference {max_diff:e} dB at line {worst}"
    );
}

/// NTIA's own point-to-point test cases (`p2p.csv` and `pfls.csv` in NTIA's
/// repository), whose expected losses are given to 0.01 dB.
#[test]
fn ntia_p2p_csv() {
    // h_tx, h_rx, epsilon, sigma, N_0, f_mhz, pol, climate, time, location,
    // situation, mdvar, A_db
    const CASES: [[f64; 13]; 5] = [
        [
            10.0, 1.0, 15.0, 0.008, 301.0, 230.0, 1.0, 5.0, 50.0, 17.0, 23.0, 12.0, 207.65,
        ],
        [
            3.0, 1.5, 15.0, 0.008, 301.0, 480.0, 1.0, 5.0, 22.0, 22.0, 22.0, 12.0, 157.10,
        ],
        [
            15.0, 3.0, 15.0, 0.008, 301.0, 990.0, 0.0, 4.0, 15.0, 40.0, 50.0, 12.0, 178.53,
        ],
        [
            3.0, 5.0, 15.0, 0.008, 301.0, 5600.0, 0.0, 2.0, 90.0, 30.0, 88.0, 12.0, 183.26,
        ],
        [
            1.5, 10.0, 15.0, 0.008, 301.0, 8800.0, 1.0, 1.0, 23.0, 95.0, 20.0, 12.0, 218.91,
        ],
    ];
    // Each line in NTIA's PFL format: the number of intervals, their length,
    // the elevations.
    let pfls: Vec<Vec<f64>> = include_str!("fixtures/ntia_pfls.csv")
        .lines()
        .map(|line| line.split(',').map(|v| v.trim().parse().unwrap()).collect())
        .collect();
    assert_eq!(pfls.len(), CASES.len());
    for (c, pfl) in CASES.iter().zip(&pfls) {
        assert_eq!(pfl.len(), pfl[0] as usize + 3);
        let params = P2pParams {
            tx_height_m: c[0],
            rx_height_m: c[1],
            profile: &pfl[2..],
            resolution_m: pfl[1],
            epsilon: c[2],
            sigma: c[3],
            n_0: c[4],
            frequency_mhz: c[5],
            polarization: Polarization::try_from(c[6] as i32).unwrap(),
            climate: Climate::try_from(c[7] as i32).unwrap(),
            variability: Variability::try_from(c[11] as i32).unwrap(),
        };
        let loss = p2p_tls(&params, c[8], c[9], c[10]).unwrap();
        assert!(
            (loss.loss_db - c[12]).abs() <= 0.005,
            "{} vs {}",
            loss.loss_db,
            c[12]
        );
    }
}

fn flat(profile: &[f64], resolution_m: f64) -> P2pParams<'_> {
    P2pParams {
        tx_height_m: 10.0,
        rx_height_m: 2.0,
        profile,
        resolution_m,
        climate: Climate::ContinentalTemperate,
        n_0: 301.0,
        frequency_mhz: 868.0,
        polarization: Polarization::Vertical,
        epsilon: 15.0,
        sigma: 0.005,
        variability: Variability::new(VariabilityMode::Mobile),
    }
}

/// What NTIA leaves to its caller: a profile of a path, of some length.
#[test]
fn refuses_what_is_not_a_path() {
    let one = [100.0];
    let two = [100.0, 120.0];
    assert_eq!(
        p2p_cr(&flat(&[], 100.0), 50.0, 50.0),
        Err(Error::PathDistance)
    );
    assert_eq!(
        p2p_cr(&flat(&one, 100.0), 50.0, 50.0),
        Err(Error::PathDistance)
    );
    for resolution in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            p2p_cr(&flat(&two, resolution), 50.0, 50.0),
            Err(Error::PathDistance)
        );
    }
    let loss = p2p_cr(&flat(&two, 100.0), 50.0, 50.0).unwrap();
    assert_eq!(loss.intermediate.d_km, 0.1);
    // The percentages are checked first, and named as CR names them.
    assert_eq!(
        p2p_cr(&flat(&[], 100.0), 0.0, 50.0),
        Err(Error::InvalidConfidence)
    );
    assert_eq!(
        p2p_cr(&flat(&two, 100.0), 50.0, 100.0),
        Err(Error::InvalidReliability)
    );
    assert!(!loss.warnings.contains(Warnings::FREQUENCY));
}
