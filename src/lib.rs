// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Óscar García Amor <ogarcia@connectical.com>

//! The ITS Irregular Terrain Model (ITM), better known as the Longley-Rice
//! model, in area and point-to-point prediction modes.
//!
//! ITM predicts the median and the variability of the basic transmission loss
//! of a radio path between 20 MHz and 20 GHz over irregular terrain, in one
//! of two modes:
//!
//! - Point-to-point mode takes the terrain profile between the terminals and
//!   reads the horizons, the effective heights and the terrain irregularity
//!   from it. It is the mode for a known path, as one drawn from a digital
//!   elevation model.
//! - Area mode needs no profile: the terrain is described by a single
//!   irregularity figure, Δh, and the horizons are estimated from the antenna
//!   heights and how carefully the sites were chosen. It is the mode for
//!   estimates where only a distance is known.
//!
//! This is a translation of NTIA's reference implementation, ITM version 1.4
//! (<https://github.com/NTIA/itm>), and it gives the same results as that C++
//! to within floating point noise; see the crate's README for how that was
//! checked.
//!
//! NTIA's entry points are here as [`p2p_tls`] and [`area_tls`], where the
//! quantiles are given as time, location and situation percentages, and
//! [`p2p_cr`] and [`area_cr`], where they are given as confidence and
//! reliability.
//!
//! The [`pyitm`] module is something else: a reproduction, bugs included, of
//! the `area()` function of the Python package pyitm 0.3, for programs moving
//! off it that need their results to stay the same. Use it only for that.
//!
//! # Examples
//!
//! The loss over 50 km of hilly ground at 868 MHz, between antennas 10 and 2 m
//! high, exceeded in no more than 10% of the time and locations (90%
//! reliability) with 50% confidence:
//!
//! ```
//! use longley_rice::{
//!     AreaParams, Climate, Polarization, SitingCriteria, Variability, VariabilityMode, area_cr,
//! };
//!
//! let params = AreaParams {
//!     tx_height_m: 10.0,
//!     rx_height_m: 2.0,
//!     tx_siting: SitingCriteria::Random,
//!     rx_siting: SitingCriteria::Random,
//!     distance_km: 50.0,
//!     delta_h_m: 90.0,
//!     climate: Climate::ContinentalTemperate,
//!     n_0: 301.0,
//!     frequency_mhz: 868.0,
//!     polarization: Polarization::Vertical,
//!     epsilon: 15.0,
//!     sigma: 0.005,
//!     variability: Variability::new(VariabilityMode::Mobile),
//! };
//! let loss = area_cr(&params, 50.0, 90.0)?;
//! assert!(loss.loss_db > loss.intermediate.a_fs_db);
//! assert!(loss.warnings.is_empty());
//! # Ok::<(), longley_rice::Error>(())
//! ```
//!
//! The same between two given points 20 km apart, over a ridge in between,
//! from the terrain's elevation every 100 m:
//!
//! ```
//! use longley_rice::{Climate, P2pParams, Polarization, Variability, VariabilityMode, p2p_cr};
//!
//! let profile: Vec<f64> = (0..=200)
//!     .map(|i| {
//!         let x = f64::from(i) / 200.0;
//!         120.0 + 300.0 * (-((x - 0.5) / 0.08).powi(2)).exp()
//!     })
//!     .collect();
//! let params = P2pParams {
//!     tx_height_m: 10.0,
//!     rx_height_m: 2.0,
//!     profile: &profile,
//!     resolution_m: 100.0,
//!     climate: Climate::ContinentalTemperate,
//!     n_0: 301.0,
//!     frequency_mhz: 868.0,
//!     polarization: Polarization::Vertical,
//!     epsilon: 15.0,
//!     sigma: 0.005,
//!     variability: Variability::new(VariabilityMode::Mobile),
//! };
//! let loss = p2p_cr(&params, 50.0, 90.0)?;
//! assert_eq!(loss.intermediate.d_km, 20.0);
//! assert!(loss.loss_db > loss.intermediate.a_fs_db);
//! # Ok::<(), longley_rice::Error>(())
//! ```

mod complex;
mod error;
mod itm;
mod params;
pub mod pyitm;
mod warnings;

pub use error::Error;
pub use params::{
    AreaParams, Climate, P2pParams, Polarization, SitingCriteria, Variability, VariabilityMode,
};
pub use warnings::Warnings;

/// The outcome of a prediction.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Loss {
    /// The basic transmission loss, in dB, for the quantiles asked.
    pub loss_db: f64,
    /// What should make the result be used with care, if anything.
    pub warnings: Warnings,
    /// Values computed on the way, as NTIA's `IntermediateValues` has them.
    pub intermediate: IntermediateValues,
}

/// The values NTIA's `_Ex` entry points hand back besides the loss.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct IntermediateValues {
    /// Horizon elevation angles of the transmitter and receiver, in radians.
    pub theta_hzn: [f64; 2],
    /// Horizon distances of the transmitter and receiver, in metres.
    pub d_hzn_m: [f64; 2],
    /// Effective heights of the transmitter and receiver, in metres.
    pub h_e_m: [f64; 2],
    /// Surface refractivity, in N-units: N_0 itself in area mode, scaled by
    /// the height of the path above the sea in point-to-point mode.
    pub n_s: f64,
    /// The terrain irregularity parameter, in metres.
    pub delta_h_m: f64,
    /// The reference attenuation, the median loss relative to free space before
    /// the variability, in dB.
    pub a_ref_db: f64,
    /// The free space basic transmission loss, in dB.
    pub a_fs_db: f64,
    /// The path distance, in kilometres.
    pub d_km: f64,
    /// Which propagation mode the reference attenuation comes from.
    pub mode: PropagationMode,
}

/// The region of the path the reference attenuation was computed for.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PropagationMode {
    /// Within the smooth earth line-of-sight distance.
    LineOfSight = 1,
    /// Beyond the horizons, where diffraction dominates.
    Diffraction = 2,
    /// Far beyond the horizons, where tropospheric scatter dominates.
    Troposcatter = 3,
}

/// The loss with the variability given as time, location and situation
/// percentages, each strictly between 0 and 100: NTIA's `ITM_AREA_TLS_Ex`.
///
/// Which of the three count depends on the mode of variability in `params`:
/// single message mode uses only the situation, accidental mode time and
/// situation, mobile mode time (as time and location together) and situation,
/// and broadcast mode all three. The ones that do not count are still checked.
pub fn area_tls(
    params: &AreaParams,
    time: f64,
    location: f64,
    situation: f64,
) -> Result<Loss, Error> {
    itm::area_tls(params, time, location, situation)
}

/// The loss with the variability given as confidence and reliability
/// percentages, each strictly between 0 and 100: NTIA's `ITM_AREA_CR_Ex`.
///
/// This is [`area_tls`] with the reliability as the time, 50 as the location
/// and the confidence as the situation, and it is meant for the mobile and
/// accidental modes of variability, where those are what the two quantiles
/// mean.
pub fn area_cr(params: &AreaParams, confidence: f64, reliability: f64) -> Result<Loss, Error> {
    itm::area_tls(params, reliability, 50.0, confidence).map_err(cr_error)
}

/// The loss along a terrain profile, with the variability given as time,
/// location and situation percentages, each strictly between 0 and 100:
/// NTIA's `ITM_P2P_TLS_Ex`.
///
/// Which of the three count depends on the mode of variability in `params`,
/// as in [`area_tls`].
///
/// A profile of fewer than two points, or a resolution that is not a positive
/// finite number, is refused with [`Error::PathDistance`]. NTIA's code does
/// not check these: it reads whatever its PFL array says.
pub fn p2p_tls(
    params: &P2pParams,
    time: f64,
    location: f64,
    situation: f64,
) -> Result<Loss, Error> {
    itm::p2p_tls(params, time, location, situation)
}

/// The loss along a terrain profile, with the variability given as confidence
/// and reliability percentages, each strictly between 0 and 100: NTIA's
/// `ITM_P2P_CR_Ex`.
///
/// This is [`p2p_tls`] with the reliability as the time, 50 as the location
/// and the confidence as the situation, as [`area_cr`] is to [`area_tls`].
pub fn p2p_cr(params: &P2pParams, confidence: f64, reliability: f64) -> Result<Loss, Error> {
    itm::p2p_tls(params, reliability, 50.0, confidence).map_err(cr_error)
}

/// Converts TLS error codes for time and situation into CR error codes for
/// confidence and reliability.
fn cr_error(error: Error) -> Error {
    match error {
        Error::InvalidTime => Error::InvalidReliability,
        Error::InvalidSituation => Error::InvalidConfidence,
        other => other,
    }
}
