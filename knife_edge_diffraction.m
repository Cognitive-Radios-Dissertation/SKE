% Single Knife Edge Diffraction Simulation
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
%
% This script implements a Single Knife Edge diffraction model over terrain using MATLAB.
% It uses the Fresnel-Kirchhoff diffraction parameter (v) and Lee's approximation to calculate diffraction loss.

clear; clc; close all;

% --- Parameters ---
% Frequency
f_MHz = 970;
f = f_MHz * 1e6;       % Frequency in Hz
c = 3e8;               % Speed of light (m/s)
lambda = c / f;        % Wavelength (m)

% Antenna Heights
h_tx_agl = 52.0;       % Transmitter height above ground (m)
h_rx_agl = 2.4;        % Receiver height above ground (m)

% Simulation Setup
max_dist = 10000;      % Simulation distance (m)
step_dist = 100;       % Step size for receiver position (m)

% --- Terrain Definition ---
% We create a Gaussian hill to act as the obstacle
hill_center = 5000;    % Center of the hill (m)
hill_height = 100.0;   % Peak height of the hill (m)
hill_width = 500.0;    % Width parameter (sigma) of the Gaussian (m)

get_terrain_height = @(x) hill_height * exp(-((x - hill_center).^2) / (2 * hill_width^2));

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

tx_x = 0;
tx_y_terrain = get_terrain_height(tx_x);
tx_y = tx_y_terrain + h_tx_agl;

disp('Starting simulation...');
disp(['Frequency: ' num2str(f_MHz) ' MHz']);
disp(['Tx Height: ' num2str(h_tx_agl) ' m']);
disp(['Rx Height: ' num2str(h_rx_agl) ' m']);

for i = 1:length(rx_distances)
    d = rx_distances(i);

    rx_x = d;
    rx_y_terrain = get_terrain_height(rx_x);
    rx_y = rx_y_terrain + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    dist_3d = sqrt((rx_x - tx_x)^2 + (rx_y - tx_y)^2);
    % FSPL(dB) = 32.44 + 20log10(d_km) + 20log10(f_MHz)
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction Loss
    % We need to find the point with maximum diffraction parameter v (nu)

    % Check terrain points between Tx and Rx to find the dominant obstacle
    num_check_points = ceil(d / 10); % Check every ~10m
    if num_check_points < 2
        num_check_points = 2;
    end
    x_check = linspace(tx_x, rx_x, num_check_points);

    % Exclude endpoints to avoid division by zero or checking Tx/Rx themselves
    if length(x_check) > 2
        x_check = x_check(2:end-1);

        y_terrain_check = get_terrain_height(x_check);

        % Line of Sight (LOS) calculation
        % y - y1 = m * (x - x1)
        slope = (rx_y - tx_y) / (rx_x - tx_x);
        y_los_check = tx_y + slope .* (x_check - tx_x);

        % Calculate height h of obstacle relative to LOS
        % h is positive if the obstacle blocks the LOS (terrain above LOS)
        h_vec = y_terrain_check - y_los_check;

        % Distances from obstacle to Tx (d1) and Rx (d2)
        % Using horizontal distance approximation which is standard for these ratios
        d1_vec = x_check - tx_x;
        d2_vec = rx_x - x_check;

        % Calculate Fresnel-Kirchhoff diffraction parameter v (nu)
        % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        nu_vec = h_vec .* sqrt((2/lambda) .* ((1./d1_vec) + (1./d2_vec)));

        % Find the maximum nu (the dominant obstacle)
        nu_max = max(nu_vec);

        % Calculate Diffraction Loss L_d(v)
        % Using Lee's approximation for single knife edge diffraction
        if nu_max <= -0.78
            L_d = 0;
        else
            v = nu_max;
            % L_d = 6.9 + 20 * log10(sqrt((v - 0.1)^2 + 1) + v - 0.1)
            L_d = 6.9 + 20 * log10(sqrt((v - 0.1)^2 + 1) + v - 0.1);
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

% Subplot 1: Path Loss vs Distance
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

% Area plot for terrain
area(x_full/1000, y_terrain_full, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2]);
hold on;

% Plot Tx
plot(tx_x/1000, tx_y, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
text(tx_x/1000, tx_y + 20, 'Tx', 'HorizontalAlignment', 'center');

% Plot Rx at max distance for visualization
rx_x_demo = max_dist;
rx_y_demo = get_terrain_height(rx_x_demo) + h_rx_agl;
plot(rx_x_demo/1000, rx_y_demo, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
text(rx_x_demo/1000, rx_y_demo + 20, 'Rx', 'HorizontalAlignment', 'center');

% Draw LOS line from Tx to Rx at max distance
line([tx_x/1000, rx_x_demo/1000], [tx_y, rx_y_demo], 'Color', 'r', 'LineStyle', '--');

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Terrain Profile and Setup');
ylim([-10, max(y_terrain_full) + 100]);

disp('Simulation Complete.');
