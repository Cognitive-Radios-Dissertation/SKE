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

R_e = 6371000;         % Earth Radius (m)
k_factor = 4/3;        % Effective Earth Radius Factor

% --- Terrain Definition ---
% We create a Gaussian hill to act as the obstacle
% Hill centered at 5 km (5000 m), height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

for i = 1:length(rx_distances)
    d = rx_distances(i);

    rx_x = d;
    % Heights above ground
    tx_y_agl = h_tx_agl;
    rx_y_agl = h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    dist_3d = sqrt(d^2 + (rx_y_agl - tx_y_agl)^2); % Approximate slant range
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction Loss

    % Check terrain points between Tx and Rx
    num_check_points = ceil(d / 10); % Check every ~10m
    if num_check_points < 2
        num_check_points = 2;
    end
    x_check = linspace(0, d, num_check_points);

    % Exclude endpoints
    if length(x_check) > 2
        x_check = x_check(2:end-1);

        % Terrain height (geometric)
        y_terrain_check = get_terrain_height(x_check);

        % Earth Bulge
        % h = x(d-x) / (2 * k * Re)
        h_bulge = (x_check .* (d - x_check)) / (2 * k_factor * R_e);

        % Effective Terrain Height (Terrain + Bulge)
        y_effective = y_terrain_check + h_bulge;

        % Tx and Rx Effective Heights
        % Relative to the chord connecting the projection of Tx and Rx on Earth surface.
        % The chord is the reference line (y=0 approx).

        y_tx_eff = get_terrain_height(0) + h_tx_agl;
        y_rx_eff = get_terrain_height(d) + h_rx_agl;

        % Line of Sight (LOS) calculation
        % y_los = y1 + slope * (x - x1)
        slope = (y_rx_eff - y_tx_eff) / d;
        y_los_check = y_tx_eff + slope .* x_check;

        % Calculate height h of obstacle above LOS
        h_vec = y_effective - y_los_check;

        % Distances
        d1_vec = x_check;
        d2_vec = d - x_check;

        % Fresnel-Kirchhoff parameter nu
        nu_vec = h_vec .* sqrt((2/lambda) .* ((1./d1_vec) + (1./d2_vec)));

        % Find dominant obstacle
        nu_max = max(nu_vec);

        % Calculate Diffraction Loss using Fresnel Integrals
        % C(v) = integral of cos(pi*t^2/2) from 0 to v
        % S(v) = integral of sin(pi*t^2/2) from 0 to v

        C_val = integral(@(t) cos(pi*t.^2/2), 0, nu_max);
        S_val = integral(@(t) sin(pi*t.^2/2), 0, nu_max);

        % F_diff = (1+i)/2 * [ (0.5 - C) - i(0.5 - S) ]
        % |F_diff| = (1/sqrt(2)) * sqrt( (0.5 - C)^2 + (0.5 - S)^2 )
        F_mag = (1/sqrt(2)) * sqrt((0.5 - C_val)^2 + (0.5 - S_val)^2);

        L_d = -20 * log10(F_mag);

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

% Subplot 2: Terrain Profile with Earth Bulge (for Max Distance)
subplot(2, 1, 2);
d_demo = max_dist;
x_full = linspace(0, d_demo, 1000);
y_terrain_full = get_terrain_height(x_full);
h_bulge_full = (x_full .* (d_demo - x_full)) / (2 * k_factor * R_e);
y_effective_full = y_terrain_full + h_bulge_full;

% Area plot for effective terrain
area(x_full/1000, y_effective_full, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2]);
hold on;
plot(x_full/1000, y_terrain_full, 'g--', 'LineWidth', 1); % Show original terrain too

% Tx and Rx
y_tx_eff_demo = get_terrain_height(0) + h_tx_agl;
y_rx_eff_demo = get_terrain_height(d_demo) + h_rx_agl;

plot(0, y_tx_eff_demo, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
text(0, y_tx_eff_demo + 20, 'Tx', 'HorizontalAlignment', 'center');

plot(d_demo/1000, y_rx_eff_demo, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
text(d_demo/1000, y_rx_eff_demo + 20, 'Rx', 'HorizontalAlignment', 'center');

% Draw LOS
line([0, d_demo/1000], [y_tx_eff_demo, y_rx_eff_demo], 'Color', 'r', 'LineStyle', '--');

grid on;
xlabel('Distance (km)');
ylabel('Effective Height (m)');
title('Effective Terrain Profile (with Earth Bulge) at Max Distance');
legend('Effective Terrain', 'Geometric Terrain', 'Location', 'best');
ylim([-10, max(y_effective_full) + 100]);

disp('Simulation Complete.');
