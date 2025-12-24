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

% Earth Parameters for Effective Earth Radius Model
Re = 6371e3;           % Earth Radius (m)
k_factor = 4/3;        % Standard Refraction Factor
Re_eff = k_factor * Re; % Effective Earth Radius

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
tx_y_terrain = get_terrain_height(tx_x);
% Tx absolute height (relative to terrain surface at x=0)
tx_y_abs = tx_y_terrain + h_tx_agl;

% Define Fresnel Integral functions
fun_c = @(t) cos(pi*t.^2/2);
fun_s = @(t) sin(pi*t.^2/2);

fprintf('Starting simulation over %d km...\n', max_dist/1000);

for i = 1:length(rx_distances)
    d = rx_distances(i);

    rx_x = d;
    rx_y_terrain = get_terrain_height(rx_x);
    rx_y_abs = rx_y_terrain + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    % Straight line distance between Tx and Rx
    dist_3d = sqrt((rx_x - tx_x)^2 + (rx_y_abs - tx_y_abs)^2);
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction Loss
    % We need to find the point with maximum diffraction parameter v (nu)

    % Check terrain points between Tx and Rx
    num_check_points = ceil(d / 10); % Check every ~10m
    if num_check_points < 10
        num_check_points = 10;
    end
    x_check = linspace(tx_x, rx_x, num_check_points);

    % Exclude endpoints
    if length(x_check) > 2
        x_check = x_check(2:end-1);

        y_terrain_check = get_terrain_height(x_check);

        % Effective Earth Radius Correction (Bulge)
        % The earth curvature appears as a bulge between Tx and Rx.
        % For a link of length d, the bulge height at distance x is:
        % h_bulge = x * (d - x) / (2 * Re_eff)
        % where x is the distance from one end (Tx).
        h_bulge = (x_check .* (d - x_check)) ./ (2 * Re_eff);

        % The effective terrain height that blocks the "straight" LOS
        y_effective_terrain = y_terrain_check + h_bulge;

        % Line of Sight (LOS) calculation
        % The LOS is a straight line connecting Tx and Rx in this coordinate system
        slope = (rx_y_abs - tx_y_abs) / (d - 0);
        y_los_check = tx_y_abs + slope .* x_check;

        % Calculate height h of obstacle above LOS
        % h is positive if the obstacle blocks the LOS
        h_vec = y_effective_terrain - y_los_check;

        % Distances from obstacle to Tx (d1) and Rx (d2)
        d1_vec = x_check;
        d2_vec = d - x_check;

        % Calculate Fresnel-Kirchhoff diffraction parameter v (nu)
        % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        nu_vec = h_vec .* sqrt((2/lambda) .* ((1./d1_vec) + (1./d2_vec)));

        % Find the maximum nu (the dominant obstacle)
        nu_max = max(nu_vec);

        % Calculate Diffraction Loss J(v) using Fresnel Integrals
        % J(v) = -20*log10( |(1+j)/2 * int_v^inf exp(-j*pi*t^2/2) dt| )

        % Calculate Fresnel Integrals C(v) and S(v)
        % Using MATLAB's integral function for accuracy
        C_val = integral(fun_c, 0, nu_max);
        S_val = integral(fun_s, 0, nu_max);

        % Exact Diffraction Loss formula
        % L_d = -10 * log10( ((0.5 - C_val)^2 + (0.5 - S_val)^2) / 2 )

        % Compute term inside log
        term = ((0.5 - C_val)^2 + (0.5 - S_val)^2) / 2;

        % Avoid log10(0) if term is extremely small (deep shadow)
        if term < 1e-20
            term = 1e-20;
        end

        L_d = -10 * log10(term);

        % If nu is very negative (clear LOS), loss should theoretically be 0.
        if L_d < 0
             L_d = 0;
        end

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
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz)']);
legend('Total Path Loss', 'Free Space Path Loss', 'Location', 'best');

% Subplot 2: Terrain Profile with LOS
subplot(2, 1, 2);
x_full = linspace(0, max_dist, 1000);
y_terrain_full = get_terrain_height(x_full);

% Calculate Effective Earth Profile for the max distance link
% This visualizes the "bulge" that contributes to diffraction
h_bulge_vis = (x_full .* (max_dist - x_full)) ./ (2 * Re_eff);
y_eff_vis = y_terrain_full + h_bulge_vis;

% Plot Effective Terrain (Grey background)
area(x_full/1000, y_eff_vis, 'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'none', 'DisplayName', 'Effective Earth Profile');
hold on;

% Plot True Terrain (Green foreground)
area(x_full/1000, y_terrain_full, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2], 'DisplayName', 'True Terrain');

% Plot Tx
plot(tx_x/1000, tx_y_abs, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b', 'DisplayName', 'Tx');
text(tx_x/1000, tx_y_abs + 20, 'Tx', 'HorizontalAlignment', 'center');

% Plot Rx at max distance for visualization
rx_x_demo = max_dist;
rx_y_demo = get_terrain_height(rx_x_demo) + h_rx_agl;
plot(rx_x_demo/1000, rx_y_demo, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r', 'DisplayName', 'Rx');
text(rx_x_demo/1000, rx_y_demo + 20, 'Rx', 'HorizontalAlignment', 'center');

% Draw LOS
line([tx_x/1000, rx_x_demo/1000], [tx_y_abs, rx_y_demo], 'Color', 'r', 'LineStyle', '--', 'DisplayName', 'LOS');

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Terrain Profile with Effective Earth Curvature (k=4/3)');
ylim([-10, max(y_eff_vis) + 100]);
legend('Location', 'best');

disp('Simulation Complete.');
