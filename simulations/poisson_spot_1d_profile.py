"""
Poisson spot: radial intensity profile from the Huygens-Fresnel integral.

Evaluates numerically Eq. (1) of the article

    U(r) = u0 * Integral_R^inf  rho * exp(i*pi*rho^2/(lambda*z))
                                    * exp(-rho^2/sigma^2)
                                    * J0(2*pi*r*rho/(lambda*z))  d rho

and plots the normalized intensity I = |U(r)|^2 as a function of the
distance r from the center of the shadow.

Usage:
    python poisson_spot_1d_profile.py

Edit the values in the "PARAMETERS" block at the bottom of the file to
explore how each physical quantity changes the pattern.
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.special import j0

# np.trapz was renamed to np.trapezoid in NumPy 2.0
_trapezoid = getattr(np, "trapezoid", None) or np.trapz


def poisson_spot_simulation(wavelength_nm, R_mm, z_m, sigma_m,
                            r_max_mm=4.0, n_r=401, rho_max_m=0.05, n_rho=5001):
    """Return (r_mm, normalized intensity) for an opaque disk of radius R.

    wavelength_nm : wavelength of the light [nm]
    R_mm          : radius of the opaque object [mm]
    z_m           : propagation distance used in the Fresnel phase [m]
    sigma_m       : 1/e width of the incident Gaussian beam [m]
    """
    # Unit conversion to SI
    lmbda = wavelength_nm * 1e-9
    R = R_mm * 1e-3
    z = z_m
    sigma = sigma_m

    # Observation points on the screen (radial coordinate r)
    r_mm = np.linspace(-r_max_mm, r_max_mm, n_r)
    r = r_mm * 1e-3

    # Integration variable in the object plane: from the rim R outwards.
    # The Gaussian envelope makes the integrand negligible beyond rho_max.
    rho = np.linspace(R, rho_max_m, n_rho)

    U = np.zeros(len(r), dtype=np.complex128)
    for i, current_r in enumerate(r):
        integrand = (
            rho
            * np.exp(1j * np.pi * rho**2 / (lmbda * z))       # Fresnel phase
            * np.exp(-rho**2 / sigma**2)                       # Gaussian beam
            * j0(2 * np.pi * current_r * rho / (lmbda * z))    # azimuthal integral
        )
        U[i] = _trapezoid(integrand, rho)

    intensity = np.abs(U) ** 2
    intensity /= np.max(intensity)
    return r_mm, intensity


def plot_poisson_spot(r_mm, intensity, title=None, save_as=None):
    plt.style.use("seaborn-v0_8-whitegrid")
    fig, ax = plt.subplots(figsize=(10, 6))

    ax.plot(r_mm, intensity, label="Huygens-Fresnel integral",
            color="#1f77b4", linewidth=2)
    ax.set_title(title or "Poisson spot: simulated diffraction pattern",
                 fontsize=16, pad=20)
    ax.set_xlabel("Distance from the center $r$ [mm]", fontsize=14)
    ax.set_ylabel("Intensity [arb. units]", fontsize=14)
    ax.set_xlim(r_mm.min() * 1.05, r_mm.max() * 1.05)
    ax.set_ylim(-0.01, 1.1)
    ax.tick_params(axis="both", which="major", labelsize=12)
    ax.legend(fontsize=12, loc="upper right")
    ax.axhline(0, color="gray", linewidth=0.5, linestyle="--")
    ax.axvline(0, color="gray", linewidth=0.5, linestyle="--")
    plt.tight_layout()

    if save_as:
        fig.savefig(save_as, dpi=200)
        print(f"Figure saved as {save_as}")
    plt.show()


if __name__ == "__main__":
    # ---------------- PARAMETERS (reference values, Table 2) ----------------
    wavelength_nm = 635    # wavelength [nm]
    R_mm = 2.0             # object radius [mm]
    z_m = 1.0              # distance [m]
    sigma_m = 0.015        # Gaussian beam width [m]  (1.5 cm)
    # ------------------------------------------------------------------------

    N_F = (R_mm * 1e-3) ** 2 / (wavelength_nm * 1e-9 * z_m)
    print(f"Fresnel number N_F = {N_F:.2f}")

    r_mm, intensity = poisson_spot_simulation(wavelength_nm, R_mm, z_m, sigma_m)
    plot_poisson_spot(
        r_mm, intensity,
        title=(f"Poisson spot  (λ = {wavelength_nm} nm, R = {R_mm} mm, "
               f"z = {z_m} m, σ = {sigma_m*100:.1f} cm)"),
        save_as="poisson_spot_1d_profile.png",
    )
