# Single Knife Edge Diffraction Simulation (MATLAB)

This project implements a physically rigorous Single Knife Edge diffraction model over a synthetic terrain using MATLAB.

## Description

The script calculates the total path loss between a transmitter and a receiver moving along a path. It accounts for:
1.  **Free Space Path Loss (FSPL):** The loss of signal strength as it travels through free space.
2.  **Effective Earth Radius:** Accounts for atmospheric refraction and earth curvature using a standard k-factor of 4/3.
3.  **Knife Edge Diffraction Loss:** The additional loss caused by an obstacle (terrain) blocking the Line of Sight (LOS), calculated using the exact Fresnel-Kirchhoff diffraction parameter ($\nu$) and Fresnel integrals.

## Parameters

*   **Frequency:** 970 MHz
*   **Transmitter Height:** 52 m (above ground)
*   **Receiver Height:** 2.4 m (above ground)
*   **Terrain:** A synthetic Gaussian hill centered at 5 km with a height of 100 m.

## Physics & Mathematics

### Free Space Path Loss
$$L_{fs} = 32.44 + 20\log_{10}(d_{km}) + 20\log_{10}(f_{MHz})$$

### Effective Earth Curvature
To account for the curvature of the Earth and atmospheric refraction, an effective Earth radius $R_{eff} = k \cdot R_e$ is used (where $k=4/3$ and $R_e \approx 6371$ km). The earth's curvature appears as a parabolic bulge added to the terrain height relative to the straight chord connecting the transmitter and receiver locations on the sphere:
$$h_{bulge}(x) = \frac{x(d - x)}{2 R_{eff}}$$
This effectively raises the terrain, potentially blocking the Line of Sight even if the flat-earth geometry implies clearance.

### Diffraction Parameter ($\nu$)
For each point on the effective terrain (Terrain + Bulge) between the transmitter and receiver, the diffraction parameter is calculated:
$$\nu = h \sqrt{\frac{2}{\lambda} (\frac{1}{d_1} + \frac{1}{d_2})}$$
where:
*   $h$ is the height of the obstacle (effective terrain) above the straight Line of Sight (LOS) connecting Tx and Rx.
*   $d_1$ is the distance from Tx to the obstacle.
*   $d_2$ is the distance from the obstacle to Rx.
*   $\lambda$ is the wavelength.

The point with the maximum $\nu$ is considered the dominant "knife edge".

### Diffraction Loss (Fresnel Integrals)
The diffraction loss $L_d$ (in dB) is calculated using the complex Fresnel Integral $F(\nu) = C(\nu) + iS(\nu)$:
$$C(\nu) = \int_0^\nu \cos\left(\frac{\pi t^2}{2}\right) dt, \quad S(\nu) = \int_0^\nu \sin\left(\frac{\pi t^2}{2}\right) dt$$

$$L_d(\nu) = -10 \log_{10}\left( \frac{(0.5 - C(\nu))^2 + (0.5 - S(\nu))^2}{2} \right)$$

This provides a physically exact solution for the Single Knife Edge model compared to approximations.

## Usage

1.  Open MATLAB.
2.  Run the script `knife_edge_diffraction.m`.
3.  The script will generate a figure with two subplots:
    *   **Path Loss vs Distance:** Shows the total path loss and the FSPL baseline.
    *   **Terrain Profile:** Visualizes the True Terrain, the Effective Earth Profile (showing curvature effects), the Transmitter, the Receiver, and the Line of Sight.
