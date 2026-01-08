% Single Knife Edge Diffraction Simulation over Terrain
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
% Method: Fresnel Integrals (Exact) with Effective Earth Radius (k=4/3)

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
R_earth = 6371e3;      % Earth Radius (m)
k_factor = 4/3;        % Standard atmosphere refraction
R_eff = k_factor * R_earth;

% --- Terrain Definition ---
% Gaussian hill centered at 5 km, height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

tx_x = 0;
tx_y_terrain = get_terrain_height(tx_x);
tx_y = tx_y_terrain + h_tx_agl;

disp('Starting Simulation...');

for i = 1:length(rx_distances)
    d = rx_distances(i);

    rx_x = d;
    rx_y_terrain = get_terrain_height(rx_x);
    rx_y = rx_y_terrain + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    dist_3d = sqrt((rx_x - tx_x)^2 + (rx_y - tx_y)^2);
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction Loss

    % Check terrain points between Tx and Rx
    num_check_points = ceil(d / 10);
    if num_check_points < 100
        num_check_points = 100; % Ensure enough resolution
    end
    x_check = linspace(tx_x, rx_x, num_check_points);

    % Exclude endpoints
    if length(x_check) > 2
        x_check = x_check(2:end-1);

        % Terrain height at check points
        y_terrain_check = get_terrain_height(x_check);

        % Earth curvature correction (Bulge)
        % The bulge height relative to the straight chord between sea-level endpoints
        % But here we are working with x as distance along surface.
        % The effective obstruction height increases due to earth curvature.
        % h_bulge = (d1 * d2) / (2 * R_eff)
        d1_vec = x_check - tx_x;
        d2_vec = rx_x - x_check;
        h_bulge = (d1_vec .* d2_vec) / (2 * R_eff);

        % Effective obstacle height (Terrain + Earth Bulge)
        y_effective_obstacle = y_terrain_check + h_bulge;

        % Line of Sight (LOS) calculation (Straight line between Tx and Rx)
        slope = (rx_y - tx_y) / (rx_x - tx_x);
        y_los_check = tx_y + slope .* (x_check - tx_x);

        % Calculate height h of obstacle above LOS
        % h is positive if the obstacle blocks the LOS
        h_vec = y_effective_obstacle - y_los_check;

        % Calculate Fresnel-Kirchhoff diffraction parameter v (nu)
        % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        nu_vec = h_vec .* sqrt((2/lambda) .* ((1./d1_vec) + (1./d2_vec)));

        % Find the maximum nu (the dominant obstacle)
        nu_max = max(nu_vec);

        % Calculate Diffraction Loss using Fresnel Integrals
        L_d = calculate_fresnel_loss(nu_max);
    else
        L_d = 0;
    end

    path_losses(i) = L_fs + L_d;
    diffraction_losses(i) = L_d;
    fspl_losses(i) = L_fs;
end

disp('Simulation Complete. Plotting...');

% --- Plotting ---
figure('Name', 'Diffraction Analysis', 'NumberTitle', 'off', 'Position', [100, 100, 1000, 800]);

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

% Subplot 2: Geometry Visualization (for max distance)
subplot(2, 1, 2);
x_full = linspace(0, max_dist, 1000);
y_terrain_full = get_terrain_height(x_full);

% Calculate Earth Bulge for the max distance link (to show effective profile)
d_total = max_dist;
h_bulge_full = (x_full .* (d_total - x_full)) / (2 * R_eff);
y_effective_full = y_terrain_full + h_bulge_full;

% Plot Terrain
area(x_full/1000, y_terrain_full, 'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'none', 'DisplayName', 'Terrain');
hold on;
plot(x_full/1000, y_effective_full, 'g-', 'LineWidth', 1.5, 'DisplayName', 'Effective Earth Profile (k=4/3)');

% Plot Tx
plot(tx_x/1000, tx_y, 'b^', 'MarkerSize', 8, 'MarkerFaceColor', 'b', 'DisplayName', 'Tx');

% Plot Rx at max distance
rx_x_demo = max_dist;
rx_y_demo = get_terrain_height(rx_x_demo) + h_rx_agl;
plot(rx_x_demo/1000, rx_y_demo, 'rv', 'MarkerSize', 8, 'MarkerFaceColor', 'r', 'DisplayName', 'Rx');

% Draw LOS
line([tx_x/1000, rx_x_demo/1000], [tx_y, rx_y_demo], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1.5, 'DisplayName', 'LOS Path');

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Link Geometry (Max Distance)');
legend('Location', 'best');
ylim([min(y_terrain_full)-10, max([y_effective_full, tx_y, rx_y_demo]) + 50]);


% --- Local Functions ---

function L_dB = calculate_fresnel_loss(v)
    % Calculates diffraction loss in dB using exact Fresnel integrals
    % J(v) = -20 log10 | F(v) |
    % F(v) = (1+j)/2 * integral(exp(-j*pi*t^2/2), v, inf)

    % Define the integrand
    fun = @(t) exp(-1j * pi * t.^2 / 2);

    % Compute the complex Fresnel integral from v to infinity
    % Using 'integral' function which is standard in MATLAB
    F_val = integral(fun, v, Inf);

    % Normalize
    % The factor (1+j)/2 ensures that for v -> -inf, Loss -> 0 dB (Field = 1)
    F_complex = ((1 + 1j) / 2) * F_val;

    % Calculate magnitude
    mag = abs(F_complex);

    % Convert to dB
    % Loss is usually positive quantity subtracted from gain, or added to path loss.
    % Path Loss = FSPL - 20*log10(|E/E0|)
    % So L_dB = -20 * log10(mag)
    L_dB = -20 * log10(mag);

    % Ensure non-negative loss?
    % In physics, diffraction can cause gain (constructive interference) -> negative loss.
    % However, path loss is usually strictly defined. If gain, L_dB is negative.
    % The user asked for "Pathloss vs Distance".
    % We keep the sign. If it dips below FSPL, that's physical reality (Fresnel zones).
end
