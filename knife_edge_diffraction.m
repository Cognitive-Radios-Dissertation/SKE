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
R_e = 6371e3;          % Earth Radius (m)
k_factor = 4/3;        % Effective Earth Radius Factor
R_prime = k_factor * R_e;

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
tx_terrain = get_terrain_height(tx_x);
tx_y_abs = tx_terrain + h_tx_agl;

% Fresnel Integral Function Handle
fresnel_fun = @(t) exp(-1i * pi * t.^2 / 2);

for i = 1:length(rx_distances)
    d = rx_distances(i);

    rx_x = d;
    rx_terrain = get_terrain_height(rx_x);
    rx_y_abs = rx_terrain + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    dist_3d = sqrt(d^2 + (rx_y_abs - tx_y_abs)^2);
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction Loss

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

        % Earth Bulge for this specific link distance D=d
        % h_bulge(x) = x(d-x) / (2 * k * Re)
        y_bulge_check = (x_check .* (d - x_check)) ./ (2 * R_prime);

        % Effective Obstacle Height (Terrain + Bulge)
        y_effective_check = y_terrain_check + y_bulge_check;

        % Line of Sight (LOS) calculation
        % y - y1 = m * (x - x1)
        slope = (rx_y_abs - tx_y_abs) / (rx_x - tx_x);
        y_los_check = tx_y_abs + slope .* (x_check - tx_x);

        % Calculate height h of obstacle above LOS
        % h is positive if the obstacle blocks the LOS
        h_vec = y_effective_check - y_los_check;

        % Distances from obstacle to Tx (d1) and Rx (d2)
        d1_vec = x_check - tx_x;
        d2_vec = rx_x - x_check;

        % Calculate Fresnel-Kirchhoff diffraction parameter v (nu)
        % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        nu_vec = h_vec .* sqrt((2/lambda) .* ((1./d1_vec) + (1./d2_vec)));

        % Find the maximum nu (the dominant obstacle)
        nu_max = max(nu_vec);

        % Calculate Diffraction Loss using Fresnel Integrals
        % F(v) = 0.5 - (1+i)/2 * integral(0->v) exp(-i*pi*t^2/2) dt

        % Compute integral using MATLAB's integral function
        % integral() handles complex values and scalar bounds
        I_val = integral(fresnel_fun, 0, nu_max);

        % Calculate Field Strength factor
        factor = (1 + 1i) / 2;
        F_val = 0.5 - factor * I_val;

        % Loss in dB
        % Loss = -20 * log10(|F|)
        % If F is 0 (infinite loss), cap it
        if abs(F_val) < 1e-10
            L_d = 200;
        else
            L_d = -20 * log10(abs(F_val));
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

% Subplot 2: Terrain Profile with LOS (for Max Distance)
subplot(2, 1, 2);

% Recalculate geometry for max distance to visualize
d_max = max_dist;
x_full = linspace(0, d_max, 1000);
y_terrain_full = get_terrain_height(x_full);
y_bulge_full = (x_full .* (d_max - x_full)) ./ (2 * R_prime);
y_effective_full = y_terrain_full + y_bulge_full;

% Area plot for effective terrain
area(x_full/1000, y_effective_full, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2]);
hold on;
% Plot original terrain for reference
plot(x_full/1000, y_terrain_full, 'g--', 'LineWidth', 1);

% Tx
tx_y_final = get_terrain_height(0) + h_tx_agl;
plot(0, tx_y_final, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
text(0, tx_y_final + 20, 'Tx', 'HorizontalAlignment', 'left');

% Rx
rx_y_final = get_terrain_height(d_max) + h_rx_agl;
plot(d_max/1000, rx_y_final, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
text(d_max/1000, rx_y_final + 20, 'Rx', 'HorizontalAlignment', 'right');

% LOS Line
line([0, d_max/1000], [tx_y_final, rx_y_final], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1.5);

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Effective Terrain Profile (Max Distance Link)');
legend('Effective Terrain (Terrain + Earth Bulge)', 'Original Terrain', 'Tx', 'Rx', 'LOS');
ylim([-10, max(y_effective_full) + 150]);

disp('Simulation Complete.');
