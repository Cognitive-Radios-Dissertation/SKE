% Single Knife Edge Diffraction Simulation over Terrain
% Implements rigorous Fresnel Integral diffraction calculation
% Includes Effective Earth Radius correction (k=4/3)

clear; clc; close all;

% --- Physical Constants and Parameters ---
c_mps = 299792458;          % Speed of light (m/s)
R_earth_m = 6371000;        % Earth mean radius (m)
k_factor = 4/3;             % Standard atmosphere refraction
R_eff_m = k_factor * R_earth_m; % Effective Earth Radius (m)

% --- System Parameters ---
f_MHz = 970;
f_Hz = f_MHz * 1e6;
lambda_m = c_mps / f_Hz;

h_tx_agl_m = 52.0;          % Transmitter height above ground (m)
h_rx_agl_m = 2.4;           % Receiver height above ground (m)

% --- Simulation Configuration ---
max_dist_m = 10000;         % Max simulation distance (m)
step_dist_m = 100;          % Step size (m)
rx_distances_m = 100:step_dist_m:max_dist_m;

% --- Terrain Definition ---
% Gaussian hill: centered at 5 km, height 100 m, width 500 m
% Returns terrain elevation relative to flat earth datum at distance x
get_terrain_height_m = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Arrays for Results ---
total_path_loss_dB = zeros(size(rx_distances_m));
diffraction_loss_dB = zeros(size(rx_distances_m));
fspl_dB = zeros(size(rx_distances_m));

% --- Fresnel Integral Functions ---
% C(nu) = integral cos(pi*t^2/2) dt from 0 to nu
calc_C = @(nu) integral(@(t) cos(pi*t.^2/2), 0, nu);
% S(nu) = integral sin(pi*t^2/2) dt from 0 to nu
calc_S = @(nu) integral(@(t) sin(pi*t.^2/2), 0, nu);

fprintf('Starting Simulation...\n');

for i = 1:length(rx_distances_m)
    d_m = rx_distances_m(i); % Current total link distance

    % Tx is at x=0
    % Rx is at x=d_m

    % 1. Free Space Path Loss (FSPL)
    % Calculate slant distance including elevation difference
    % Note: Simplified FSPL often uses horizontal distance d_m for d >> h,
    % but we can be more precise.
    tx_elev_m = get_terrain_height_m(0) + h_tx_agl_m;
    rx_elev_m = get_terrain_height_m(d_m) + h_rx_agl_m;
    dist_slant_m = sqrt(d_m^2 + (tx_elev_m - rx_elev_m)^2);

    L_fs_dB = 20 * log10(dist_slant_m) + 20 * log10(f_Hz) - 147.55;
    % Alternatively: 20*log10(4*pi*d/lambda)
    % L_fs_dB = 20 * log10((4 * pi * dist_slant_m) / lambda_m);

    % 2. Single Knife Edge Diffraction Calculation
    % We need to analyze the terrain profile between Tx and Rx

    % Define check points along the path
    num_points = ceil(d_m / 10); % Check every ~10m
    if num_points < 3
        num_points = 3;
    end
    x_vec_m = linspace(0, d_m, num_points);

    % Exclude Tx and Rx points themselves to avoid division by zero in geometry
    x_check_m = x_vec_m(2:end-1);

    if isempty(x_check_m)
        nu_max = -Inf; % No obstacles
    else
        % A. Effective Earth Curvature Correction
        % The bulge height at distance x for a link of length d_m
        h_bulge_m = (x_check_m .* (d_m - x_check_m)) / (2 * R_eff_m);

        % B. Effective Terrain Profile
        % H_eff = Terrain_Elevation + Earth_Bulge
        terrain_z_m = get_terrain_height_m(x_check_m);
        h_eff_terrain_m = terrain_z_m + h_bulge_m;

        % C. Line of Sight (LOS) Geometry
        % We define the LOS as a straight line between Effective Tx and Effective Rx
        % Effective Tx Elevation: H_tx_eff = Terrain(0) + Bulge(0) + h_tx_agl
        % Bulge(0) is 0.
        h_tx_eff_m = get_terrain_height_m(0) + h_tx_agl_m;
        h_rx_eff_m = get_terrain_height_m(d_m) + h_rx_agl_m;

        % LOS height at x_check
        slope = (h_rx_eff_m - h_tx_eff_m) / d_m;
        y_los_m = h_tx_eff_m + slope * x_check_m;

        % D. Vertical Clearance (h)
        % h is defined as positive if the obstacle is above the LOS (blockage)
        h_clearance_m = h_eff_terrain_m - y_los_m;

        % E. Fresnel-Kirchhoff Parameter (nu)
        % d1 = distance from Tx to obstacle
        % d2 = distance from obstacle to Rx
        d1_m = x_check_m;
        d2_m = d_m - x_check_m;

        % nu = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        % Note: h_clearance_m is positive for obstruction.
        term_geom = sqrt( (2 / lambda_m) * ( (1./d1_m) + (1./d2_m) ) );
        nu_vec = h_clearance_m .* term_geom;

        % F. Identify Dominant Obstacle (Single Knife Edge)
        [nu_max, idx_max] = max(nu_vec);
    end

    % 3. Calculate Diffraction Loss using Fresnel Integrals
    % Field strength ratio relative to free space:
    % F = (1+i)/2 * [ (0.5 - C(nu)) - i*(0.5 - S(nu)) ]

    C_val = calc_C(nu_max);
    S_val = calc_S(nu_max);

    real_part = 0.5 - C_val;
    imag_part = 0.5 - S_val;

    % F_complex = ((1+1i)/2) * (real_part - 1i * imag_part);
    % Let's expand to be safe with signs:
    % (1+i)/2 = 0.5 + 0.5i
    % Term2 = real_part - i*imag_part
    % Product = (0.5 * real_part) + (0.5 * -i * imag_part) + (0.5i * real_part) + (0.5i * -i * imag_part)
    %         = 0.5*real + (-0.5i*imag) + 0.5i*real + 0.5*imag
    %         = 0.5*(real + imag) + i*0.5*(real - imag)

    F_mag = abs( ((1+1i)/2) * (real_part - 1i*imag_part) );

    % Path Loss dB = -20 log10(|F|)
    % If |F| > 1, Loss is negative (Gain).
    L_d_dB = -20 * log10(F_mag);

    % Store results
    diffraction_loss_dB(i) = L_d_dB;
    fspl_dB(i) = L_fs_dB;
    total_path_loss_dB(i) = L_fs_dB + L_d_dB;
end

% --- Visualization ---
figure('Name', 'Diffraction Simulation', 'Position', [100, 100, 1000, 800]);

% Plot 1: Path Loss
subplot(2, 1, 1);
plot(rx_distances_m / 1000, total_path_loss_dB, 'b-', 'LineWidth', 2);
hold on;
plot(rx_distances_m / 1000, fspl_dB, 'k--', 'LineWidth', 1.5);
grid on;
xlabel('Distance (km)');
ylabel('Path Loss (dB)');
title(sprintf('Path Loss vs Distance (f = %.1f MHz)', f_MHz));
legend('Total Path Loss (FSPL + Diffraction)', 'Free Space Path Loss', 'Location', 'Best');

% Plot 2: Geometry for Maximum Distance
subplot(2, 1, 2);

% Recalculate geometry for max_dist_m for plotting
d_final_m = max_dist_m;
x_plot_m = linspace(0, d_final_m, 1000);

% Earth Bulge for max distance link
h_bulge_plot_m = (x_plot_m .* (d_final_m - x_plot_m)) / (2 * R_eff_m);

% Effective Terrain
terrain_z_plot_m = get_terrain_height_m(x_plot_m);
h_eff_terrain_plot_m = terrain_z_plot_m + h_bulge_plot_m;

% LOS Line
h_tx_eff_m = get_terrain_height_m(0) + h_tx_agl_m; % (Bulge is 0 at x=0)
h_rx_eff_m = get_terrain_height_m(d_final_m) + h_rx_agl_m; % (Bulge is 0 at x=d)
y_los_plot_m = linspace(h_tx_eff_m, h_rx_eff_m, length(x_plot_m));

% Plot Effective Terrain
area(x_plot_m / 1000, h_eff_terrain_plot_m, 'FaceColor', [0.7 0.7 0.7], 'EdgeColor', 'none', 'DisplayName', 'Effective Terrain (w/ Bulge)');
hold on;
plot(x_plot_m / 1000, terrain_z_plot_m, 'g--', 'LineWidth', 1, 'DisplayName', 'Actual Terrain');

% Plot LOS
plot(x_plot_m / 1000, y_los_plot_m, 'r-', 'LineWidth', 1.5, 'DisplayName', 'Line of Sight');

% Plot Tx and Rx
plot(0, h_tx_eff_m, 'b^', 'MarkerSize', 8, 'MarkerFaceColor', 'b', 'DisplayName', 'Tx');
plot(d_final_m / 1000, h_rx_eff_m, 'bv', 'MarkerSize', 8, 'MarkerFaceColor', 'b', 'DisplayName', 'Rx');

grid on;
xlabel('Distance (km)');
ylabel('Effective Height (m)');
title('Link Geometry (Effective Earth Profile) for Max Distance');
legend('Location', 'Best');
ylim([min(terrain_z_plot_m)-50, max(h_eff_terrain_plot_m)+150]);

fprintf('Simulation Complete.\n');
