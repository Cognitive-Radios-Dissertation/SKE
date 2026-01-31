% Single Knife Edge Diffraction Simulation over Terrain
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
% Method: Exact Fresnel Integral with Effective Earth Radius (k=4/3)

clear; clc; close all;

% --- Parameters ---
f_MHz = 970;
f = f_MHz * 1e6;       % Frequency in Hz
c = 3e8;               % Speed of light (m/s)
lambda = c / f;        % Wavelength (m)

h_tx_agl = 52.0;       % Transmitter height above ground (m)
h_rx_agl = 2.4;        % Receiver height above ground (m)

k_factor = 4/3;        % Standard atmosphere refraction
Re = 6371e3;           % Earth Radius (m)
Re_eff = k_factor * Re; % Effective Earth Radius

max_dist = 10000;      % Simulation distance (m)
step_dist = 50;        % Step size for receiver position (m)

% --- Terrain Definition ---
% Gaussian hill centered at 5 km (5000 m), height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

% Transmitter position (fixed)
tx_x = 0;
tx_y_terrain = get_terrain_height(tx_x);
% In the "curved earth, straight ray" model, we define the chord between
% the sea-level projections of Tx and Rx as the x-axis reference for that link.
% The earth bulge is added to the terrain.
% For the loop, 'd' changes, so the bulge profile changes for each Rx position.

fprintf('Running simulation for %d points...\n', length(rx_distances));

for i = 1:length(rx_distances)
    d = rx_distances(i);
    rx_x = d;

    % 1. Free Space Path Loss (FSPL)
    % Distance is slant range
    rx_y_terrain = get_terrain_height(rx_x);
    % Height difference (ignoring curvature for FSPL distance approx is fine for short range)
    h_diff = (rx_y_terrain + h_rx_agl) - (tx_y_terrain + h_tx_agl);
    dist_3d = sqrt(d^2 + h_diff^2);

    L_fs = 20 * log10(dist_3d) + 20 * log10(f) - 147.55;
    % Note: 20log10(d) + 20log10(f) - 147.55 is standard FSPL where d in m, f in Hz
    % Or: 32.44 + 20log10(d_km) + 20log10(f_MHz)
    % Let's use the one consistent with previous code but precise:
    % L_fs = 20*log10(4*pi*d/lambda)
    L_fs = 20 * log10((4 * pi * dist_3d) / lambda);

    % 2. Knife Edge Diffraction Loss

    % Define points along the path to check for blockage
    % Resolution: check every 10m
    num_check_points = ceil(d / 10);
    if num_check_points < 3
        num_check_points = 3;
    end
    x_vec = linspace(tx_x, rx_x, num_check_points);

    % We exclude the exact Tx and Rx points from checking for diffraction peaks
    % (though physically the ground reflection point is separate, here we look for obstacles)
    x_check = x_vec(2:end-1);

    if isempty(x_check)
        L_d = 0;
    else
        % Terrain height at check points
        y_terr = get_terrain_height(x_check);

        % Calculate Earth Bulge for this specific link length d
        % Bulge h = x * (d - x) / (2 * Re_eff)
        d1_vec = x_check - tx_x;
        d2_vec = rx_x - x_check;
        h_bulge = (d1_vec .* d2_vec) / (2 * Re_eff);

        % Effective Terrain Height (Terrain + Earth Curvature)
        y_eff = y_terr + h_bulge;

        % Line of Sight (LoS) Calculation
        % The LoS is a straight line between Tx and Rx effective positions.
        % At x=0 (Tx), bulge=0. Height = Terrain(0) + h_tx
        % At x=d (Rx), bulge=0. Height = Terrain(d) + h_rx
        y_tx_eff = get_terrain_height(tx_x) + h_tx_agl;
        y_rx_eff = get_terrain_height(rx_x) + h_rx_agl;

        slope = (y_rx_eff - y_tx_eff) / (rx_x - tx_x);
        y_los = y_tx_eff + slope .* (x_check - tx_x);

        % Clearance h (vertical distance from LoS to obstacle top)
        % Positive h means obstruction (obstacle above LoS)
        h_clearance = y_eff - y_los;

        % Calculate Fresnel-Kirchhoff diffraction parameter v (nu)
        % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        % Note: Using 1/d1 + 1/d2 is equivalent to (d1+d2)/(d1*d2) = d / (d1*d2)
        term_geom = sqrt((2 * d) ./ (lambda .* d1_vec .* d2_vec));
        v_vec = h_clearance .* term_geom;

        % Identify the Dominant Obstacle (Single Knife Edge)
        % We take the maximum v along the path
        [v_max, idx_max] = max(v_vec);

        % Calculate Diffraction Loss using Exact Fresnel Integral
        % F(v) = integral from v to Inf of exp(-i*pi*t^2/2) dt
        % Loss (dB) = -20 * log10( |F(v)| / |F(-Inf)| )
        % Free space (v -> -Inf) magnitude is sqrt(2).

        % Optimization: For very clear LoS (v < -5), loss is 0.
        if v_max < -5
            L_d = 0;
        else
            % Define the integrand
            fun = @(t) exp(-1i * pi * t.^2 / 2);

            % Compute integral
            % precision: standard tolerances are usually fine
            try
                F_val = integral(fun, v_max, Inf);
                mag_F = abs(F_val);

                % Reference magnitude (free space) is |1-i| = sqrt(2) ~ 1.414
                mag_ref = sqrt(2);

                ratio = mag_F / mag_ref;

                % Convert to dB (Loss is positive dB)
                % ratio is Gain (linear). Loss_dB = -20 log10(ratio)
                L_d = -20 * log10(ratio);

                % Ensure non-negative loss for very small numerical noise?
                % Actually, diffraction can provide gain (constructive interference)
                % in the lit region (v < 0). The "fresnel thing" captures this oscillation.
                % The user said "pathloss vs distance", so we keep the sign.
                % Usually Path Loss increases, so we add L_d. If L_d is negative (gain), path loss decreases.
            catch
                % Fallback if integral fails (unlikely)
                L_d = 0;
            end
        end
    end

    diffraction_losses(i) = L_d;
    path_losses(i) = L_fs + L_d;
end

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
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz, SKE Model)']);
legend('Total Path Loss', 'Free Space Path Loss', 'Location', 'best');

% Subplot 2: Geometry for Maximum Distance Link
% To visualize the physics, we plot the effective earth profile for the longest link
subplot(2, 1, 2);

d_plot = max_dist;
x_plot = linspace(0, d_plot, 1000);
y_terr_plot = get_terrain_height(x_plot);

% Calculate bulge for this specific link
h_bulge_plot = (x_plot .* (d_plot - x_plot)) / (2 * Re_eff);
y_eff_plot = y_terr_plot + h_bulge_plot;

% Area plot for Effective Terrain
area(x_plot/1000, y_eff_plot, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2]);
hold on;
% Plot original terrain (dashed) for comparison
plot(x_plot/1000, y_terr_plot, 'k:', 'LineWidth', 1);

% Tx and Rx
y_tx_eff_plot = get_terrain_height(0) + h_tx_agl; % Bulge is 0 at x=0
y_rx_eff_plot = get_terrain_height(d_plot) + h_rx_agl; % Bulge is 0 at x=d

plot(0, y_tx_eff_plot, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
plot(d_plot/1000, y_rx_eff_plot, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');

% LoS Line
line([0, d_plot/1000], [y_tx_eff_plot, y_rx_eff_plot], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1.5);

grid on;
xlabel('Distance (km)');
ylabel('Effective Height (m)');
title(['Effective Geometry at Max Distance (k=' num2str(k_factor, '%.2f') ')']);
legend('Effective Terrain (w/ Bulge)', 'Original Terrain', 'Tx', 'Rx', 'Line of Sight');
ylim([min(y_terr_plot)-50, max(y_eff_plot)+150]);

disp('Simulation Complete.');
