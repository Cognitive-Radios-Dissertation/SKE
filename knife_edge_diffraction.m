% Single Knife Edge Diffraction Simulation over Terrain
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
% Model: Single Knife Edge (SKE) with Earth Curvature (k=4/3) and Fresnel Integrals

clear; clc; close all;

% --- Parameters ---
f_MHz = 970;
f = f_MHz * 1e6;       % Frequency in Hz
c = 3e8;               % Speed of light (m/s)
lambda = c / f;        % Wavelength (m)

h_tx_agl = 52.0;       % Transmitter height above ground (m)
h_rx_agl = 2.4;        % Receiver height above ground (m)

max_dist = 10000;      % Simulation distance (m)
step_dist = 100;       % Step size for receiver position (m)

k_factor = 4/3;        % Effective Earth radius factor
R_earth_true = 6371e3; % Earth radius in meters
R_e = k_factor * R_earth_true; % Effective Earth radius

% --- Terrain Definition ---
% We create a Gaussian hill to act as the obstacle
% Hill centered at 5 km (5000 m), height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Fresnel Integral Functions ---
% Define anonymous functions for Fresnel integrals C(v) and S(v)
% C(x) = integral from 0 to x of cos(pi*t^2/2) dt
% S(x) = integral from 0 to x of sin(pi*t^2/2) dt
fresnel_C = @(x) integral(@(t) cos(pi*t.^2/2), 0, x);
fresnel_S = @(x) integral(@(t) sin(pi*t.^2/2), 0, x);

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

tx_x = 0;
tx_y_terrain = get_terrain_height(tx_x);
tx_y_agl = tx_y_terrain + h_tx_agl;

% Pre-calculate some constants
const_factor = sqrt(2/lambda);

fprintf('Running simulation for %d points...\n', length(rx_distances));

for i = 1:length(rx_distances)
    d = rx_distances(i);

    rx_x = d;
    rx_y_terrain = get_terrain_height(rx_x);
    rx_y_agl = rx_y_terrain + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    % Using 3D distance between Tx and Rx antennas
    % Need to account for earth curvature in straight line distance?
    % For FSPL, usually slant range is sufficient.
    % Difference in height including earth curvature over 10km is small for dist calc,
    % but we can be precise.
    % Angle subtended by d at center of earth: theta = d / R_e (approx)
    % But let's stick to standard Euclidean distance for FSPL as if flat,
    % or arc length. 10km is short enough.
    % Let's use simple Euclidean approx:
    dist_3d = sqrt((rx_x - tx_x)^2 + (rx_y_agl - tx_y_agl)^2);
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction Loss with Earth Curvature

    % Points to check for obstruction between Tx and Rx
    num_check_points = 200; % Higher resolution for accurate peak finding
    x_check = linspace(tx_x, rx_x, num_check_points);

    % We don't check exactly at Tx and Rx to avoid undefined geometry
    if length(x_check) > 2
        x_check = x_check(2:end-1);

        % Terrain height at check points
        y_terrain_check = get_terrain_height(x_check);

        % Earth curvature bulge height at x_check
        % The earth bulges UP relative to the chord connecting Tx and Rx (at sea level)
        % h_bulge = (d1 * d2) / (2 * R_e)
        d1_vec = x_check - tx_x;
        d2_vec = rx_x - x_check;
        h_bulge = (d1_vec .* d2_vec) / (2 * R_e);

        % Effective obstacle height (Terrain + Earth Bulge)
        y_obstacle_eff = y_terrain_check + h_bulge;

        % Line of Sight (LOS) Line from Tx to Rx
        % This is the straight line (chord) between Tx and Rx antennas
        % Tx effective height at x=0 is y_tx_agl (since bulge is 0)
        % Rx effective height at x=d is y_rx_agl (since bulge is 0)
        slope = (rx_y_agl - tx_y_agl) / (rx_x - tx_x);
        y_los_check = tx_y_agl + slope .* (x_check - tx_x);

        % Clearance h: Vertical distance from Obstacle to LOS
        % Positive h means obstacle is ABOVE the LOS (blockage)
        h_vec = y_obstacle_eff - y_los_check;

        % Calculate Fresnel-Kirchhoff diffraction parameter v (nu) for each point
        % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        term_dist = (1./d1_vec) + (1./d2_vec);
        nu_vec = h_vec .* const_factor .* sqrt(term_dist);

        % Find the maximum nu (the dominant obstacle)
        [nu_max, idx_max] = max(nu_vec);

        % Calculate Diffraction Loss J(v) using Fresnel Integrals
        % J(v) = -20 * log10( |F(v)| )
        % F(v) = [ (1+j)/2 ] * [ (0.5 - C(v)) - j(0.5 - S(v)) ]
        % Magnitude |F(v)| = (1/sqrt(2)) * sqrt( (0.5-C)^2 + (0.5-S)^2 )
        % J(v) = -20 * log10( (1/sqrt(2)) * sqrt(...) )
        %      = -10 * log10( 0.5 * ( (0.5-C)^2 + (0.5-S)^2 ) )

        v = nu_max;

        % Evaluate Fresnel integrals for the max v
        % Note: integral() is relatively slow, but we only do it once per Rx location
        C_v = fresnel_C(v);
        S_v = fresnel_S(v);

        term = 0.5 * ((0.5 - C_v)^2 + (0.5 - S_v)^2);

        % To avoid log of zero if term is extremely small (deep shadow)
        if term < 1e-20
            term = 1e-20;
        end

        L_d = -10 * log10(term);

        % Diffraction loss cannot be negative (gain) in this context (SKE)
        % Theoretically for v < -0.7 it oscillates around 0 dB.
        % We usually clamp it to >= 0 or take the absolute value of the math result.
        % The formula handles gain (negative loss) as fluctuations around 0.
        % For plotting "Loss", we usually keep the sign. Negative loss = signal enhancement.
    else
        L_d = 0;
    end

    path_losses(i) = L_fs + L_d;
    diffraction_losses(i) = L_d;
    fspl_losses(i) = L_fs;

    if mod(i, 20) == 0
        fprintf('Processing distance %.1f km... L_d = %.2f dB\n', d/1000, L_d);
    end
end

fprintf('Simulation complete.\n');

% --- Plotting ---
figure('Position', [100, 100, 1000, 800]);

% Subplot 1: Path Loss
subplot(2, 1, 1);
plot(rx_distances/1000, path_losses, 'b-', 'LineWidth', 2);
hold on;
plot(rx_distances/1000, fspl_losses, 'k--', 'LineWidth', 1.5);
grid on;
xlabel('Distance (km)');
ylabel('Path Loss (dB)');
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz, k = 4/3)']);
legend('Total Path Loss (FSPL + Diffraction)', 'Free Space Path Loss', 'Location', 'best');

% Subplot 2: Terrain Profile with LOS
subplot(2, 1, 2);
x_full = linspace(0, max_dist, 1000);
y_terrain_full = get_terrain_height(x_full);

% Calculate Earth Bulge for the FULL path to visualize curvature effect relative to flat line
% Note: The plot usually shows flat earth with "effective" terrain,
% or flat terrain with curved rays.
% Here, let's plot the "Effective Terrain" (Terrain + Bulge) for a specific link?
% No, the bulge depends on Tx and Rx positions. It's dynamic.
% So we just plot the physical terrain and maybe the worst-case LOS (e.g. at max dist).

% Plot Physical Terrain
area(x_full/1000, y_terrain_full, 'FaceColor', [0.8 0.8 0.8], 'EdgeColor', [0.4 0.4 0.4]);
hold on;

% Visualize the setup for the Max Distance case
rx_x_demo = max_dist;
d1_demo = x_full - tx_x;
d2_demo = rx_x_demo - x_full;
h_bulge_demo = (d1_demo .* d2_demo) / (2 * R_e);
y_terrain_eff_demo = y_terrain_full + h_bulge_demo;

% Plot Effective Terrain (Physical + Bulge) for the max distance link
plot(x_full/1000, y_terrain_eff_demo, 'g--', 'LineWidth', 1.5);

% Plot Tx
plot(tx_x/1000, tx_y_agl, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
text(tx_x/1000, tx_y_agl + 30, 'Tx', 'HorizontalAlignment', 'center');

% Plot Rx at max distance
rx_y_agl_demo = get_terrain_height(rx_x_demo) + h_rx_agl;
plot(rx_x_demo/1000, rx_y_agl_demo, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
text(rx_x_demo/1000, rx_y_agl_demo + 30, 'Rx', 'HorizontalAlignment', 'center');

% Draw LOS for max distance
line([tx_x/1000, rx_x_demo/1000], [tx_y_agl, rx_y_agl_demo], 'Color', 'r', 'LineStyle', '-');

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Terrain Profile (Physical vs Effective for Max Dist Link)');
legend('Physical Terrain', 'Effective Terrain (Curved Earth)', 'Location', 'best');
ylim([-20, max(y_terrain_eff_demo) + 100]);

% Create a README / Description file if needed or just output
disp('Plot generated.');
