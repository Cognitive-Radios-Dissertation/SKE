# Single Knife Edge Diffraction Simulation (MATLAB)

This project implements a Single Knife Edge diffraction model over a synthetic terrain using MATLAB. It prioritizes physical accuracy by using the exact Fresnel integral formulation and accounting for effective Earth radius.

## Description

The script calculates the total path loss between a transmitter and a receiver moving along a path. It accounts for:
1.  **Free Space Path Loss (FSPL):** The loss of signal strength as it travels through free space.
2.  **Knife Edge Diffraction Loss:** The additional loss caused by an obstacle (terrain) blocking the Line of Sight (LOS), calculated using exact Fresnel integrals.
3.  **Earth Curvature:** The effective Earth radius ($k=4/3$) is used to model the "bulge" of the earth, which effectively raises the terrain height relative to the line of sight.

## Parameters

*   **Frequency:** 970 MHz
*   **Transmitter Height:** 52 m (above ground)
*   **Receiver Height:** 2.4 m (above ground)
*   **Terrain:** A synthetic Gaussian hill centered at 5 km with a height of 100 m.
*   **Earth Radius:** 6371 km
*   **Refraction k-factor:** 4/3

## Physics & Mathematics

### Free Space Path Loss
$$L_{fs} = 32.44 + 20\log_{10}(d_{km}) + 20\log_{10}(f_{MHz})$$

### Earth Curvature (Bulge)
To account for the curvature of the earth and atmospheric refraction, an effective earth radius $R_{eff} = k \cdot R_e$ is used. The "bulge" height $h_b$ at a distance $x$ along a link of length $d$ is added to the terrain height:
$$h_b(x) = \frac{x(d-x)}{2 R_{eff}}$$

### Diffraction Parameter ($\nu$)
For each point on the terrain between the transmitter and receiver, the diffraction parameter is calculated based on the effective geometry:
$$\nu = h \sqrt{\frac{2}{\lambda} (\frac{1}{d_1} + \frac{1}{d_2})}$$
where:
*   $h$ is the height of the effective obstacle (terrain + bulge) above the straight line connecting Tx and Rx.
*   $d_1, d_2$ are distances to the obstacle.

### Fresnel Diffraction Loss
The diffraction loss is calculated using the exact Fresnel integral $F(\nu)$:
$$F(\nu) = \frac{1+j}{2} \int_{\nu}^{\infty} e^{-j \pi t^2 / 2} dt$$
$$L_d = -20 \log_{10} |F(\nu)|$$

This uses MATLAB's `integral` function for high precision.

## Usage

1.  Open MATLAB.
2.  Run the script `knife_edge_diffraction.m`.
3.  The script will generate a figure with two subplots:
    *   **Path Loss vs Distance:** Shows the total path loss and the FSPL baseline.
    *   **Effective Terrain Profile:** Visualizes the terrain with earth bulge, transmitter, receiver, and Line of Sight.
