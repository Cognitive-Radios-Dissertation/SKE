% Single Knife Edge Diffraction Simulation
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m

clear; clc; close all;

% --- Parameters ---
f_MHz = 970;
f_Hz = f_MHz * 1e6;       % Frequency in Hz
c = 3e8;               % Speed of light (m/s)
lambda = c / f_Hz;        % Wavelength (m)

h_tx_agl = 52.0;       % Transmitter height above ground (m)
h_rx_agl = 2.4;        % Receiver height above ground (m)

max_dist = 10000;      % Simulation distance (m)
step_dist = 100;       % Step size for receiver position (m)

% Earth Constants for Effective Earth Radius Model
R_e = 6371e3;          % Earth Radius (m)
k_factor = 4/3;        % Standard atmosphere k-factor
R_eff = k_factor * R_e; % Effective Earth Radius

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
tx_y_phys = tx_y_terrain + h_tx_agl; % Physical altitude

for i = 1:length(rx_distances)
    d = rx_distances(i);

    rx_x = d;
    rx_y_terrain = get_terrain_height(rx_x);
    rx_y_phys = rx_y_terrain + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    dist_3d = sqrt((rx_x - tx_x)^2 + (rx_y_phys - tx_y_phys)^2);
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction Loss

    % We need to find the point with maximum diffraction parameter v (nu)
    % considering the Effective Earth Radius (Earth Bulge)

    % Check terrain points between Tx and Rx
    num_check_points = ceil(d / 10); % Check every ~10m
    if num_check_points < 2
        num_check_points = 2;
    end
    x_check = linspace(tx_x, rx_x, num_check_points);

    if length(x_check) > 2
        % Exclude endpoints
        x_check = x_check(2:end-1);

        y_terrain_check = get_terrain_height(x_check);

        % Calculate Earth Bulge at each point
        % Bulge h = (d1 * d2) / (2 * R_eff)
        d1_vec = x_check - tx_x;
        d2_vec = rx_x - x_check;
        h_bulge = (d1_vec .* d2_vec) / (2 * R_eff);

        % Effective Obstacle Height (Terrain + Bulge)
        y_effective = y_terrain_check + h_bulge;

        % Line of Sight (LOS) Line (Straight line on the "Effective Earth" flat map)
        % Connects Tx and Rx on the effective diagram
        % Note: At x=0 and x=d, bulge is 0. So endpoints are physical heights.
        slope = (rx_y_phys - tx_y_phys) / (rx_x - tx_x);
        y_los_check = tx_y_phys + slope .* (x_check - tx_x);

        % Calculate height h of obstacle above LOS
        h_vec = y_effective - y_los_check;

        % Calculate Fresnel-Kirchhoff diffraction parameter v (nu)
        % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        nu_vec = h_vec .* sqrt((2/lambda) .* ((1./d1_vec) + (1./d2_vec)));

        % Find the maximum nu (the dominant obstacle)
        nu_max = max(nu_vec);

        % Calculate Diffraction Loss using Fresnel Integrals
        % J(v) = -20 * log10( |E/E0| )

        % Fresnel Integrals C(nu) and S(nu)
        fun_C = @(t) cos(pi*t.^2/2);
        fun_S = @(t) sin(pi*t.^2/2);

        C_val = integral(fun_C, 0, nu_max);
        S_val = integral(fun_S, 0, nu_max);

        % Complex field strength ratio E/E0
        % E/E0 = (1+j)/2 * [ (0.5 - C) - j(0.5 - S) ]
        term1 = 0.5 - C_val;
        term2 = 0.5 - S_val;

        E_ratio_complex = ((1+1j)/2) * (term1 - 1j*term2);
        E_ratio_mag = abs(E_ratio_complex);

        L_d = -20 * log10(E_ratio_mag);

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

% Subplot 2: Terrain Profile with Effective Earth
subplot(2, 1, 2);
% For visualization, we show the scenario for the MAX distance
x_full = linspace(0, max_dist, 1000);
y_terrain_full = get_terrain_height(x_full);

% Calculate Bulge for max distance link
d1_vis = x_full - tx_x;
d2_vis = max_dist - x_full;
h_bulge_vis = (d1_vis .* d2_vis) / (2 * R_eff);
y_effective_full = y_terrain_full + h_bulge_vis;

% Plot Effective Terrain (Terrain + Bulge)
area(x_full/1000, y_effective_full, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2], 'DisplayName', 'Effective Terrain (k=4/3)');
hold on;

% Plot Tx
plot(tx_x/1000, tx_y_phys, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b', 'DisplayName', 'Tx');

% Plot Rx at max distance
rx_x_demo = max_dist;
rx_y_demo = get_terrain_height(rx_x_demo) + h_rx_agl;
plot(rx_x_demo/1000, rx_y_demo, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r', 'DisplayName', 'Rx');

% Draw Straight LOS (Geometry relative to Effective Earth)
line([tx_x/1000, rx_x_demo/1000], [tx_y_phys, rx_y_demo], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1.5, 'DisplayName', 'Line of Sight');

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Effective Earth Profile (k=4/3) and Link Geometry');
legend('Location', 'best');
ylim([-10, max(y_effective_full) + 100]);

disp('Simulation Complete.');
