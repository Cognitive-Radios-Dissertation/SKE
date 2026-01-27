% Single Knife Edge Diffraction Simulation
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
% Model: Single Knife Edge with Fresnel Integrals over Curved Earth (k=4/3)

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

% Earth Constants
R_e = 6371e3;          % Earth Radius (m)
k_factor = 4/3;        % Standard Atmosphere Refraction
R_eff = k_factor * R_e;

% --- Terrain Definition ---
% Gaussian hill centered at 5 km, height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

tx_x = 0;
% Terrain height at Tx location (Elevation)
tx_z_ground = get_terrain_height(tx_x);

for i = 1:length(rx_distances)
    d = rx_distances(i); % Total link distance D

    rx_x = d;
    rx_z_ground = get_terrain_height(rx_x);

    % 1. Free Space Path Loss (FSPL)
    % Using 3D distance between antennas
    dist_3d = sqrt(d^2 + ( (rx_z_ground + h_rx_agl) - (tx_z_ground + h_tx_agl) )^2);
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction with Earth Curvature

    % Sample points between Tx and Rx
    num_check_points = ceil(d / 10); % Every ~10m
    if num_check_points < 3
        num_check_points = 3;
    end
    x_vec = linspace(tx_x, rx_x, num_check_points);

    % We want strictly between Tx and Rx
    x_check = x_vec(2:end-1);

    if isempty(x_check)
        nu_max = -10; % No obstacle, Line of Sight (approximated as very negative nu)
    else
        % Distances
        d1 = x_check;         % Distance from Tx
        d2 = d - x_check;     % Distance to Rx

        % Earth Bulge
        h_bulge = (d1 .* d2) / (2 * R_eff);

        % Terrain Elevation
        z_terrain = get_terrain_height(x_check);

        % Effective Terrain Height (Elevation + Bulge)
        z_eff = z_terrain + h_bulge;

        % LOS Line calculation
        % The LOS line connects:
        % Tx: (0, tx_z_ground + h_tx_agl)  <-- Bulge is 0 at x=0
        % Rx: (d, rx_z_ground + h_rx_agl)  <-- Bulge is 0 at x=d
        tx_h_total = tx_z_ground + h_tx_agl;
        rx_h_total = rx_z_ground + h_rx_agl;

        z_los = tx_h_total + (rx_h_total - tx_h_total) .* (x_check / d);

        % Clearance h (positive if obstruction penetrates LOS)
        h_clearance = z_eff - z_los;

        % Fresnel-Kirchhoff parameter nu
        % nu = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        term = (2/lambda) * ( (1./d1) + (1./d2) );
        nu_vec = h_clearance .* sqrt(term);

        % Find dominant obstacle (max nu)
        nu_max = max(nu_vec);
    end

    % Diffraction Loss using Fresnel Integrals
    % L_d(dB) = -20 log10( |F(nu)| ) relative to free space

    % Define Fresnel Integrals
    % C(v) = integral(cos(pi*t^2/2), 0, v)
    % S(v) = integral(sin(pi*t^2/2), 0, v)

    % Calculate C and S for nu_max
    fun_C = @(t) cos(pi*t.^2/2);
    fun_S = @(t) sin(pi*t.^2/2);

    C_val = integral(fun_C, 0, nu_max);
    S_val = integral(fun_S, 0, nu_max);

    % Magnitude of field strength relative to free space
    mag_field = 0.5 * sqrt( (1 - C_val - S_val)^2 + (C_val - S_val)^2 );

    % Loss in dB
    % Note: If mag_field > 1, L_d is negative (Gain)
    L_d = -20 * log10(mag_field);

    % Store
    path_losses(i) = L_fs + L_d;
    diffraction_losses(i) = L_d;
    fspl_losses(i) = L_fs;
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
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz)']);
legend('Total Path Loss', 'Free Space Path Loss', 'Location', 'best');

% Subplot 2: Effective Earth Profile (for Max Distance)
subplot(2, 1, 2);

% Re-calculate geometry for max_dist for visualization
d_plot = max_dist;
x_plot = linspace(0, d_plot, 1000);
d1_plot = x_plot;
d2_plot = d_plot - x_plot;
h_bulge_plot = (d1_plot .* d2_plot) / (2 * R_eff);
z_terrain_plot = get_terrain_height(x_plot);
z_eff_plot = z_terrain_plot + h_bulge_plot;

% Area plot for effective terrain
area(x_plot/1000, z_eff_plot, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2]);
hold on;

% Plot Tx and Rx (Effective positions)
tx_z_eff = get_terrain_height(0) + h_tx_agl; % Bulge is 0 at x=0
rx_z_eff = get_terrain_height(d_plot) + h_rx_agl; % Bulge is 0 at x=d

plot(0, tx_z_eff, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
text(0, tx_z_eff + 20, 'Tx', 'HorizontalAlignment', 'left');

plot(d_plot/1000, rx_z_eff, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
text(d_plot/1000, rx_z_eff + 20, 'Rx', 'HorizontalAlignment', 'right');

% Draw LOS Line
line([0, d_plot/1000], [tx_z_eff, rx_z_eff], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1.5);

grid on;
xlabel('Distance (km)');
ylabel('Effective Height (m)');
title(['Effective Earth Profile (k=4/3) at D = ' num2str(d_plot/1000) ' km']);
ylim([min(z_eff_plot)-50, max([z_eff_plot, tx_z_eff, rx_z_eff]) + 100]);
legend('Effective Terrain', 'Tx', 'Rx', 'LOS', 'Location', 'best');

disp('Simulation Complete.');
