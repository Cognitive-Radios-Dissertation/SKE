% Single Knife Edge Diffraction Simulation over Terrain
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
% Model: Single Knife Edge with Earth Curvature (k=4/3) and Exact Fresnel Integrals

clear; clc; close all;

% --- Parameters ---
f_MHz = 970;
f = f_MHz * 1e6;       % Frequency in Hz
c = 3e8;               % Speed of light (m/s)
lambda = c / f;        % Wavelength (m)

h_tx_agl = 52.0;       % Transmitter height above ground (m)
h_rx_agl = 2.4;        % Receiver height above ground (m)

max_dist = 10000;      % Simulation distance (m)
step_dist = 50;        % Step size for receiver position (m)

% Earth Parameters
R_e = 6371e3;          % Earth radius (m)
k_factor = 4/3;        % Standard atmosphere refraction
R_eff = k_factor * R_e;

% --- Terrain Definition ---
% Gaussian hill centered at 5 km, height 100 m, width 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

tx_x = 0;
tx_terrain_h = get_terrain_height(tx_x);
tx_y = tx_terrain_h + h_tx_agl;

for i = 1:length(rx_distances)
    d = rx_distances(i); % Total link distance

    rx_x = d;
    rx_terrain_h = get_terrain_height(rx_x);
    rx_y = rx_terrain_h + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    dist_3d = sqrt((rx_x - tx_x)^2 + (rx_y - tx_y)^2);
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction Loss

    % Check terrain points between Tx and Rx
    num_check_points = 500;
    x_check = linspace(tx_x, rx_x, num_check_points);

    % Remove endpoints
    if length(x_check) > 2
        x_check = x_check(2:end-1);

        y_terrain_check = get_terrain_height(x_check);

        % Calculate Earth Bulge for this specific link
        % h_bulge = (d1 * d2) / (2 * R_eff)
        d1_vec = x_check - tx_x;
        d2_vec = rx_x - x_check;
        h_bulge = (d1_vec .* d2_vec) / (2 * R_eff);

        % Effective Obstacle Height (Terrain + Bulge)
        y_obstacle_eff = y_terrain_check + h_bulge;

        % Line of Sight (LOS) height at check points (on the "flat" map with bulged terrain)
        slope = (rx_y - tx_y) / (rx_x - tx_x);
        y_los_check = tx_y + slope .* (x_check - tx_x);

        % Vertical clearance h (positive if obstacle is above LOS)
        h_vec = y_obstacle_eff - y_los_check;

        % Fresnel-Kirchhoff diffraction parameter v (nu)
        % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        nu_vec = h_vec .* sqrt((2/lambda) .* ((1./d1_vec) + (1./d2_vec)));

        % Find maximum nu (dominant obstacle)
        nu_max = max(nu_vec);

        % Calculate Diffraction Loss using exact Fresnel Integrals
        L_d = calculate_fresnel_loss(nu_max);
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
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz, Earth k=4/3)']);
legend('Total Path Loss', 'Free Space Path Loss', 'Location', 'best');

% Subplot 2: Terrain Profile for Max Distance Link
subplot(2, 1, 2);
x_full = linspace(0, max_dist, 1000);
y_terrain_full = get_terrain_height(x_full);

% Calculate Earth Bulge for the max distance link
d_max = max_dist;
h_bulge_full = (x_full .* (d_max - x_full)) / (2 * R_eff);
y_effective_full = y_terrain_full + h_bulge_full;

% Area plot for physical terrain
area(x_full/1000, y_terrain_full, 'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'none', 'DisplayName', 'Physical Terrain');
hold on;

% Plot effective terrain (with Earth bulge)
plot(x_full/1000, y_effective_full, 'g-', 'LineWidth', 2, 'DisplayName', 'Effective Terrain (k=4/3)');

% Plot Tx
plot(tx_x/1000, tx_y, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b', 'DisplayName', 'Tx');

% Plot Rx at max distance
rx_x_demo = max_dist;
rx_y_demo = get_terrain_height(rx_x_demo) + h_rx_agl;
plot(rx_x_demo/1000, rx_y_demo, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r', 'DisplayName', 'Rx');

% Draw LOS
line([tx_x/1000, rx_x_demo/1000], [tx_y, rx_y_demo], 'Color', 'r', 'LineStyle', '--', 'DisplayName', 'LOS Chord');

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Link Geometry (Max Distance)');
legend('Location', 'best');
ylim([-10, max(y_effective_full) + 100]);

disp('Simulation Complete.');

% --- Helper Functions ---

function L_d = calculate_fresnel_loss(nu)
    % Calculates diffraction loss in dB using exact Fresnel integrals

    % Fresnel Integrals C(nu) and S(nu) defined as:
    % C(x) = integral_0^x cos(pi*t^2/2) dt
    % S(x) = integral_0^x sin(pi*t^2/2) dt

    fun_c = @(t) cos(pi*t.^2/2);
    fun_s = @(t) sin(pi*t.^2/2);

    % Use 'integral' function for numerical integration
    C = integral(fun_c, 0, nu);
    S = integral(fun_s, 0, nu);

    % Complex Fresnel Integral F(v) relative to free space
    % The complex attenuation factor F(nu) is given by:
    % F(nu) = (1+i)/2 * [ (0.5 - C(nu)) - i(0.5 - S(nu)) ]

    term_real = 0.5 - C;
    term_imag = 0.5 - S;

    F_nu = ((1 + 1i) / 2) * (term_real - 1i * term_imag);

    % Path loss is -20 log10(|F(nu)|)
    L_d = -20 * log10(abs(F_nu));

    % Clamp negative loss (gain) if desired, but physically diffraction patterns oscillate
    % For "Path Loss", we typically want the loss to be additive.
    % If L_d is negative, it means signal is stronger than free space (constructive interference).
    % We leave it as is to show the "fresnel thing".
end
