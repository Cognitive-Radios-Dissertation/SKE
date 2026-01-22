% Single Knife Edge Diffraction Simulation
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m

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

% Earth Parameters
R_e = 6371e3;          % Earth radius (m)
k_factor = 4/3;        % Effective Earth radius factor
Re_eff = k_factor * R_e;

% --- Terrain Definition ---
% We create a Gaussian hill to act as the obstacle
% Hill centered at 5 km (5000 m), height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

tx_x = 0;
% For Tx y, we assume local terrain height + AGL.
% In the "flattened chord" model, at x=0 (Tx) and x=d (Rx), the bulge is 0.
tx_y_terrain = get_terrain_height(tx_x);
tx_y = tx_y_terrain + h_tx_agl;

% Define Fresnel Integrals
% C(x) = integral of cos(pi*t^2/2) from 0 to x
% S(x) = integral of sin(pi*t^2/2) from 0 to x
fun_C = @(t) cos(pi*t.^2/2);
fun_S = @(t) sin(pi*t.^2/2);

fprintf('Running simulation...\n');

for i = 1:length(rx_distances)
    d = rx_distances(i);

    rx_x = d;
    rx_y_terrain = get_terrain_height(rx_x);
    rx_y = rx_y_terrain + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    dist_3d = sqrt((rx_x - tx_x)^2 + (rx_y - tx_y)^2); % Linear approx is fine for path length
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction Loss

    % Check terrain points between Tx and Rx
    num_check_points = ceil(d / 10); % Check every ~10m
    if num_check_points < 2
        num_check_points = 2;
    end
    x_check = linspace(tx_x, rx_x, num_check_points);

    % Exclude endpoints to avoid checking Tx/Rx themselves
    if length(x_check) > 2
        x_check = x_check(2:end-1);

        % Distances from Tx (d1) and to Rx (d2)
        d1_vec = x_check - tx_x;
        d2_vec = rx_x - x_check;

        % Calculate Effective Terrain Height (Terrain + Earth Bulge)
        % Bulge relative to the chord connecting Tx and Rx
        h_bulge = (d1_vec .* d2_vec) / (2 * Re_eff);
        y_terrain_base = get_terrain_height(x_check);
        y_terrain_eff = y_terrain_base + h_bulge;

        % Line of Sight (LOS) calculation
        % In this coordinate system (relative to chord), LOS is a straight line
        slope = (rx_y - tx_y) / (rx_x - tx_x);
        y_los_check = tx_y + slope .* (x_check - tx_x);

        % Calculate height h of obstacle above LOS
        % h is positive if the obstacle blocks the LOS
        h_vec = y_terrain_eff - y_los_check;

        % Calculate Fresnel-Kirchhoff diffraction parameter v (nu)
        % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        nu_vec = h_vec .* sqrt((2/lambda) .* ((1./d1_vec) + (1./d2_vec)));

        % Find the maximum nu (the dominant obstacle)
        nu_max = max(nu_vec);

        % Calculate Diffraction Loss using exact Fresnel Integrals
        % Loss depends on the complex Fresnel integral F(v)
        % L_d = -20 * log10( |F(v)| )
        % |F(v)| = sqrt(0.5 * [ (0.5 - C(v))^2 + (0.5 - S(v))^2 ])

        C_val = integral(fun_C, 0, nu_max);
        S_val = integral(fun_S, 0, nu_max);

        term = 0.5 * ( (0.5 - C_val)^2 + (0.5 - S_val)^2 );
        L_d = -10 * log10(term);

    else
        L_d = 0;
    end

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
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz, k = ' num2str(k_factor, '%.2f') ')']);
legend('Total Path Loss', 'Free Space Path Loss', 'Location', 'best');

% Subplot 2: Terrain Profile with LOS (for max distance)
subplot(2, 1, 2);
d_demo = max_dist;
x_full = linspace(0, d_demo, 1000);

% Calculate Effective Terrain for this specific link (d_demo)
d1_full = x_full;
d2_full = d_demo - x_full;
h_bulge_full = (d1_full .* d2_full) / (2 * Re_eff);
y_terrain_base = get_terrain_height(x_full);
y_terrain_eff = y_terrain_base + h_bulge_full;

% Area plot for effective terrain
area(x_full/1000, y_terrain_eff, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2]);
hold on;
% Also plot base terrain for reference
plot(x_full/1000, y_terrain_base, 'g:', 'LineWidth', 1);

% Plot Tx
plot(tx_x/1000, tx_y, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
text(tx_x/1000, tx_y + 20, 'Tx', 'HorizontalAlignment', 'center');

% Plot Rx at max distance
rx_x_demo = d_demo;
rx_y_demo = get_terrain_height(rx_x_demo) + h_rx_agl;
plot(rx_x_demo/1000, rx_y_demo, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
text(rx_x_demo/1000, rx_y_demo + 20, 'Rx', 'HorizontalAlignment', 'center');

% Draw LOS
line([tx_x/1000, rx_x_demo/1000], [tx_y, rx_y_demo], 'Color', 'r', 'LineStyle', '--');

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Effective Terrain Profile (Curved Earth) for Max Distance Link');
legend('Effective Terrain', 'True Terrain', 'Location', 'best');
ylim([-10, max(y_terrain_eff) + 100]);

disp('Simulation Complete.');
