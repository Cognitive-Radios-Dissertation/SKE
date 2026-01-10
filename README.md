# Single Knife Edge Diffraction Simulation (MATLAB)

This project implements a Single Knife Edge diffraction model over terrain using MATLAB, incorporating **Fresnel Integrals** for exact diffraction loss calculation and **Effective Earth Radius** correction for physical accuracy.

## Description

The simulation calculates the path loss between a fixed transmitter and a moving receiver. It models the terrain as a Gaussian hill and accounts for:
1.  **Free Space Path Loss (FSPL):** Baseline loss in free space.
2.  **Earth Curvature:** Uses the "Effective Earth Radius" model ($k=4/3$) to account for atmospheric refraction and the earth's curvature. This is visualized as an "effective terrain" that bulges upward relative to the straight-line path.
3.  **Single Knife Edge Diffraction:** Identifies the dominant obstacle (knife edge) along the path and calculates the diffraction loss using the Fresnel diffraction parameter $\nu$ and exact Fresnel integrals.

## Parameters

*   **Frequency:** 970 MHz
*   **Transmitter Height:** 52 m (AGL)
*   **Receiver Height:** 2.4 m (AGL)
*   **Terrain:** Synthetic Gaussian hill (Height: 100m, Width: 500m, Center: 5km).
*   **Earth Radius Factor (k):** 4/3 (Standard atmosphere).

## Physics & Mathematics

### 1. Earth Curvature Correction
The earth's curvature is modeled by adding an "earth bulge" term to the terrain height relative to the straight-line chord between Tx and Rx:
$$ h_{bulge} = \frac{d_1 d_2}{2 k R_e} $$
Where $d_1, d_2$ are distances from the obstacle to Tx and Rx, and $R_e$ is the Earth's radius.

### 2. Diffraction Parameter ($\nu$)
The Fresnel-Kirchhoff diffraction parameter is calculated for the dominant obstacle:
$$ \nu = h \sqrt{\frac{2}{\lambda} \left(\frac{1}{d_1} + \frac{1}{d_2}\right)} $$
Where $h$ is the clearance height (obstacle height + earth bulge - LOS height). $h$ is positive if the LOS is obstructed.

### 3. Exact Diffraction Loss (Fresnel Integrals)
Instead of approximations, the simulation computes the exact Fresnel integrals:
$$ C(\nu) = \int_0^\nu \cos\left(\frac{\pi t^2}{2}\right) dt, \quad S(\nu) = \int_0^\nu \sin\left(\frac{\pi t^2}{2}\right) dt $$

The diffraction loss (in dB) is derived from the complex field strength ratio:
$$ L_d = -20 \log_{10} \left| \frac{E}{E_0} \right| = -20 \log_{10} \left( \frac{1}{\sqrt{2}} \sqrt{\left(\frac{1}{2} - C(\nu)\right)^2 + \left(\frac{1}{2} - S(\nu)\right)^2} \right) $$

## Output

Running `knife_edge_diffraction.m` generates a figure with:
1.  **Path Loss vs. Distance:** A graph comparing total path loss (FSPL + Diffraction) against pure FSPL.
2.  **Path Geometry:** A visualization of the terrain, the effective earth profile (green line), and the Line of Sight chord.
