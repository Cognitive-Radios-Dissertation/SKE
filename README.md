# Single Knife Edge Diffraction Simulation (MATLAB)

This project implements a Single Knife Edge diffraction model over a synthetic terrain using MATLAB.

## Description

The script calculates the total path loss between a transmitter and a receiver moving along a path. It accounts for:
1.  **Free Space Path Loss (FSPL):** The loss of signal strength as it travels through free space.
2.  **Knife Edge Diffraction Loss:** The additional loss caused by an obstacle (terrain) blocking the Line of Sight (LOS), calculated using the exact **Fresnel Integrals**.
3.  **Earth Curvature:** accounts for the effective earth radius ($k=4/3$) which modifies the effective terrain height relative to the line of sight.

## Parameters

*   **Frequency:** 970 MHz
*   **Transmitter Height:** 52 m (above ground)
*   **Receiver Height:** 2.4 m (above ground)
*   **Terrain:** A synthetic Gaussian hill centered at 5 km with a height of 100 m.
*   **Earth Radius:** 6371 km ($k=4/3$ effective radius factor).

## Physics & Mathematics

### Free Space Path Loss
$$L_{fs} = 32.44 + 20\log_{10}(d_{km}) + 20\log_{10}(f_{MHz})$$

### Earth Curvature & Effective Terrain
To account for the curvature of the Earth and atmospheric refraction, an effective earth radius $R_{eff} = k \cdot R_e$ (where $k=4/3$) is used. This results in a "bulge" added to the terrain height relative to the chord connecting the transmitter and receiver locations at sea level:
$$h_{bulge}(x) = \frac{x(d-x)}{2 R_{eff}}$$
The effective obstacle height is then $y_{eff} = y_{terrain} + h_{bulge}$.

### Diffraction Parameter ($\nu$)
For each point on the terrain between the transmitter and receiver, the diffraction parameter is calculated based on the effective geometry:
$$\nu = h \sqrt{\frac{2}{\lambda} (\frac{1}{d_1} + \frac{1}{d_2})}$$
where $h$ is the height of the effective obstacle above the Line of Sight connecting the antennas.

The point with the maximum $\nu$ is considered the dominant "knife edge".

### Diffraction Loss (Exact Fresnel Integral)
The diffraction loss $L_d$ (in dB) is calculated using the exact complex Fresnel integral:
$$F(\nu) = \int_{\nu}^{\infty} e^{-j \frac{\pi t^2}{2}} dt$$
$$L_d(\nu) = -20 \log_{10} \left| \frac{1+j}{2} F(\nu) \right|$$

This provides a physically accurate result, including constructive interference (negative loss) in the lit region and proper attenuation in the shadow region.

## Usage

1.  Open MATLAB.
2.  Run the script `knife_edge_diffraction.m`.
3.  The script will generate a figure with two subplots:
    *   **Path Loss vs Distance:** Shows the total path loss and the FSPL baseline.
    *   **Effective Terrain Profile:** Visualizes the effective terrain (including earth bulge), transmitter, receiver, and Line of Sight for the maximum distance link.
