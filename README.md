# Single Knife Edge Diffraction Simulation (MATLAB)

This project implements a Single Knife Edge diffraction model over a synthetic terrain using MATLAB.

## Description

The script calculates the total path loss between a transmitter and a receiver moving along a path. It accounts for:
1.  **Free Space Path Loss (FSPL):** The loss of signal strength as it travels through free space.
2.  **Knife Edge Diffraction Loss:** The additional loss caused by an obstacle (terrain) blocking the Line of Sight (LOS), calculated using the Fresnel-Kirchhoff diffraction parameter ($\nu$) and Lee's approximation.

## Parameters

*   **Frequency:** 970 MHz
*   **Transmitter Height:** 52 m (above ground)
*   **Receiver Height:** 2.4 m (above ground)
*   **Terrain:** A synthetic Gaussian hill centered at 5 km with a height of 100 m.

## Physics & Mathematics

### Free Space Path Loss
$$L_{fs} = 32.44 + 20\log_{10}(d_{km}) + 20\log_{10}(f_{MHz})$$

### Diffraction Parameter ($\nu$)
For each point on the terrain between the transmitter and receiver, the diffraction parameter is calculated:
$$\nu = h \sqrt{\frac{2}{\lambda} (\frac{1}{d_1} + \frac{1}{d_2})}$$
where:
*   $h$ is the height of the obstacle above the straight line connecting Tx and Rx.
*   $d_1$ is the distance from Tx to the obstacle.
*   $d_2$ is the distance from the obstacle to Rx.
*   $\lambda$ is the wavelength.

The point with the maximum $\nu$ is considered the dominant "knife edge".

### Diffraction Loss
The additional diffraction loss $L_d$ (in dB) is approximated as:
$$L_d(\nu) = 6.9 + 20\log_{10}(\sqrt{(\nu-0.1)^2 + 1} + \nu - 0.1)$$
for $\nu > -0.78$. Otherwise $L_d = 0$.

## Usage

1.  Open MATLAB.
2.  Run the script `knife_edge_diffraction.m`.
3.  The script will generate a figure with two subplots:
    *   **Path Loss vs Distance:** Shows the total path loss and the FSPL baseline.
    *   **Terrain Profile:** Visualizes the terrain, transmitter, receiver, and Line of Sight.
