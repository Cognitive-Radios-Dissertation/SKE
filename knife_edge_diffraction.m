% Single Knife Edge Diffraction Simulation
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
% Model: Exact Fresnel Integral with Earth Curvature (k=4/3)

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

k_factor = 4/3;        % Effective Earth Radius Factor
R_e = 6371e3;          % Earth Radius (m)
R_prime = k_factor * R_e; % Effective Earth Radius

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
% Terrain height at Tx (usually 0 for this synthetic terrain, but good to be general)
tx_y_terrain = get_terrain_height(tx_x);
tx_y = tx_y_terrain + h_tx_agl;

% Define Fresnel Integral Function
% F(v) = (1+i)/2 * [ (0.5 - 0.5i) - integral_0^v exp(-i*pi*t^2/2) dt ]
fresnel_fun = @(t) exp(-1i * pi * t.^2 / 2);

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
    % Resolution: check every ~10m or at least 100 points
    num_check_points = max(ceil(d / 10), 100);
    x_check = linspace(tx_x, rx_x, num_check_points);

    % Exclude endpoints
    if length(x_check) > 2
        x_check = x_check(2:end-1);

        y_terrain_check = get_terrain_height(x_check);

        % Calculate Earth Bulge
        % h_bulge = x * (d - x) / (2 * k * R_e)
        % Here x is distance from Tx (x_check - tx_x) since tx_x is 0.
        % If tx_x != 0, use (x_check - tx_x)
        dist_from_tx = x_check - tx_x;
        h_bulge = (dist_from_tx .* (d - dist_from_tx)) ./ (2 * R_prime);

        % Effective Terrain Height
        y_effective = y_terrain_check + h_bulge;

        % Line of Sight (LOS) calculation
        % y - y1 = m * (x - x1)
        slope = (rx_y - tx_y) / (rx_x - tx_x);
        y_los_check = tx_y + slope .* (x_check - tx_x);

        % Calculate clearance h of obstacle above LOS
        % h is positive if the obstacle blocks the LOS
        h_vec = y_effective - y_los_check;

        % Distances from obstacle to Tx (d1) and Rx (d2)
        d1_vec = x_check - tx_x;
        d2_vec = rx_x - x_check;

        % Calculate Fresnel-Kirchhoff diffraction parameter v (nu)
        % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        nu_vec = h_vec .* sqrt((2/lambda) .* ((1./d1_vec) + (1./d2_vec)));

        % Find the maximum nu (the dominant obstacle)
        [nu_max, idx_max] = max(nu_vec);

        % Calculate Diffraction Loss using Exact Fresnel Integral
        try
            integral_val = integral(fresnel_fun, 0, nu_max);
            F_nu = ((1 + 1i) / 2) * ((0.5 - 0.5i) - integral_val);
            mag = abs(F_nu);
            if mag < 1e-10
                mag = 1e-10; % Avoid log(0)
            end
            L_d = -20 * log10(mag);
        catch e
            warning('Integration failed at d=%f: %s', d, e.message);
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
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz, k = ' num2str(k_factor, '%.2f') ')']);
legend('Total Path Loss', 'Free Space Path Loss', 'Location', 'best');

% Subplot 2: Terrain Profile with LOS (for max distance)
subplot(2, 1, 2);
x_full = linspace(0, max_dist, 1000);
y_terrain_full = get_terrain_height(x_full);

% Calculate Earth Bulge for max distance scenario
h_bulge_full = (x_full .* (max_dist - x_full)) ./ (2 * R_prime);
y_effective_full = y_terrain_full + h_bulge_full;

% Plot Effective Terrain (includes Earth Curvature)
area(x_full/1000, y_effective_full, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2]);
hold on;

% Plot Original Terrain (Dashed)
plot(x_full/1000, y_terrain_full, 'g--', 'LineWidth', 1);

% Plot Tx
plot(tx_x/1000, tx_y, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
text(tx_x/1000, tx_y + 20, 'Tx', 'HorizontalAlignment', 'center');

% Plot Rx at max distance
rx_x_demo = max_dist;
rx_y_demo = get_terrain_height(rx_x_demo) + h_rx_agl; % Rx is relative to ground, not effective earth
% But on this plot, Rx height should be relative to ground (which is effectively shifted by bulge)
% Wait, if we plot effective terrain, the baseline "0" is no longer flat ground.
% The "flat" x-axis now represents the chord?
% No, the "flat" x-axis represents the path distance.
% y_effective is height above the chord.
% So we should plot Tx and Rx relative to the chord.
% Tx is at x=0. Bulge=0. y = Terrain(0) + h_tx.
% Rx is at x=d. Bulge=0. y = Terrain(d) + h_rx.
% So their positions are correct on this graph.

plot(rx_x_demo/1000, rx_y_demo, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
text(rx_x_demo/1000, rx_y_demo + 20, 'Rx', 'HorizontalAlignment', 'center');

% Draw LOS
line([tx_x/1000, rx_x_demo/1000], [tx_y, rx_y_demo], 'Color', 'r', 'LineStyle', '--');

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Effective Terrain Profile (with Earth Bulge)');
legend('Effective Terrain', 'True Terrain', 'Location', 'best');
ylim([-50, max(y_effective_full) + 100]);

disp('Simulation Complete.');
