"""
Poisson spot: two-dimensional intensity pattern with Fourier optics.

The incident field is defined on an N x N grid, an opaque circular mask
(the obstacle) is applied, and the field is propagated a distance z with
the FFT-based Fresnel operator of the LightPipes library.

Usage:
    python poisson_spot_2d_pattern.py

Requires:  pip install LightPipes numpy matplotlib
Note: keep N >= 500 to avoid aliasing (see Sec. VII of the article).
"""

from LightPipes import Begin, GaussBeam, CircScreen, Fresnel, Intensity, nm, mm, cm, m
import matplotlib.pyplot as plt

# ---------------- PARAMETERS ----------------
wavelength = 635 * nm   # wavelength
size = 25.0 * mm        # side of the computational window L
N = 4000                # grid points per side (N >= 500)
d = 4.0 * mm            # diameter of the opaque object (R = d/2)
z = 1.0 * m             # object-screen distance
w0 = 100 * mm           # Gaussian beam waist (>> d: almost uniform illumination)
zoom = 10.0 * mm        # side of the region shown in the figure
# --------------------------------------------

F = Begin(size, wavelength, N)      # empty field on the grid
F = GaussBeam(F, w0=w0)             # incident Gaussian beam
F = CircScreen(F, d / 2)            # opaque disk of radius R = d/2 (the obstacle)
F = Fresnel(F, z)                   # Fresnel propagation to the screen
I = Intensity(F)                    # I = |U|^2 (normalized)

# Crop the central region of side `zoom`
half = int(N * zoom / size / 2)
c = N // 2
I_zoom = I[c - half:c + half, c - half:c + half]

fig, ax = plt.subplots(figsize=(8, 8))
ax.imshow(
    I_zoom,
    cmap="jet",
    extent=[-zoom / 2 / mm, zoom / 2 / mm, -zoom / 2 / mm, zoom / 2 / mm],
)
ax.set_title(f"Intensity pattern at z = {z / cm:.1f} cm "
             f"(λ = {wavelength / nm:.0f} nm, R = {d / 2 / mm:.1f} mm)")
ax.set_xlabel("x [mm]")
ax.set_ylabel("y [mm]")
plt.tight_layout()
fig.savefig("poisson_spot_2d_pattern.png", dpi=200)
print("Figure saved as poisson_spot_2d_pattern.png")
plt.show()
