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
R_e = 8500e3;          % Effective Earth radius (m) (k=4/3 approx)

% --- Terrain Definition ---
% We create a Gaussian hill to act as the obstacle
% Hill centered at 5 km (5000 m), height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Diffraction Loss Function (Exact Fresnel) ---
% L_d(v) = -20 * log10( |E/E0| )
% |E/E0| = sqrt( (0.5 - C(v))^2 + (0.5 - S(v))^2 ) / sqrt(2) * sqrt(2) ?
% No, |E/E0| = (1/sqrt(2)) * sqrt( (0.5 - C(v))^2 + (0.5 - S(v))^2 )
% Note: The factor 1/sqrt(2) comes from |(1+j)/2|.
calc_diffraction_loss = @(v) -10 * log10( 0.5 * ( (0.5 - integral(@(t) cos(pi*t.^2/2), 0, v)).^2 + ...
                                                  (0.5 - integral(@(t) sin(pi*t.^2/2), 0, v)).^2 ) );

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

tx_x = 0;
tx_y_terrain = get_terrain_height(tx_x);
tx_y = tx_y_terrain + h_tx_agl;

disp('Running simulation...');

for i = 1:length(rx_distances)
    d = rx_distances(i);

    rx_x = d;
    rx_y_terrain = get_terrain_height(rx_x);
    rx_y = rx_y_terrain + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    dist_3d = sqrt((rx_x - tx_x)^2 + (rx_y - tx_y)^2);
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction Loss
    % We find the point with maximum diffraction parameter v (nu)

    % Check terrain points between Tx and Rx
    num_check_points = ceil(d / 10); % Check every ~10m
    if num_check_points < 2
        num_check_points = 2;
    end
    x_check = linspace(tx_x, rx_x, num_check_points);

    % Exclude endpoints
    if length(x_check) > 2
        x_check = x_check(2:end-1);

        y_terrain_check = get_terrain_height(x_check);

        % Line of Sight (LOS) calculation
        % Flat earth geometry for LOS reference
        slope = (rx_y - tx_y) / (rx_x - tx_x);
        y_los_check = tx_y + slope .* (x_check - tx_x);

        % Effective Earth Curvature Correction (optional but better physically)
        % The "bulge" h_earth at distance d1 from tx and d2 from rx
        d1_vec = x_check - tx_x;
        d2_vec = rx_x - x_check;

        % For "good physical" model, we subtract earth curvature from the LOS height relative to ground
        % Or easier: add earth bulge to the terrain height relative to the chord connecting Tx and Rx.
        h_earth = (d1_vec .* d2_vec) / (2 * R_e);

        % Effective obstacle height above LOS line
        % h = (y_terrain + h_earth) - y_los
        % Note: y_los is a straight line. The earth curves "up" into it relative to a flat plane.
        h_vec = (y_terrain_check + h_earth) - y_los_check;

        % Calculate Fresnel-Kirchhoff diffraction parameter v (nu)
        % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        nu_vec = h_vec .* sqrt((2/lambda) .* ((1./d1_vec) + (1./d2_vec)));

        % Find the maximum nu (the dominant obstacle)
        [nu_max, idx_max] = max(nu_vec);

        % Calculate Diffraction Loss using exact Fresnel Integrals
        L_d = calc_diffraction_loss(nu_max);

        % Ensure L_d is not negative (gain) for standard path loss models,
        % although physically it can be slightly negative (gain) due to constructive interference.
        % However, usually we floor it at 0 for "Loss".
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
legend('Total Path Loss (FSPL + SKE)', 'Free Space Path Loss', 'Location', 'best');

% Subplot 2: Terrain Profile with LOS
subplot(2, 1, 2);
x_full = linspace(0, max_dist, 1000);
y_terrain_full = get_terrain_height(x_full);

% Add Earth curvature to the visual representation?
% Usually terrain profiles are shown "flat" with curvature correction applied to h.
% Or we can show the "effective" terrain (terrain + earth bulge).
% Let's show the effective terrain to be consistent with the physics used.
d1_full = x_full - 0;
d2_full = max_dist - x_full;
% This curvature profile is relative to the chord from 0 to max_dist.
h_earth_full = (d1_full .* d2_full) / (2 * R_e);
% Wait, if we plot effective terrain for a moving Rx, it changes for every Rx.
% So we just plot the physical terrain and straight LOS, but mention curvature used in calc.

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

% Draw LOS
line([tx_x/1000, rx_x_demo/1000], [tx_y, rx_y_demo], 'Color', 'r', 'LineStyle', '--');

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Terrain Profile and Setup (Physical Terrain)');
ylim([-10, max(y_terrain_full) + 100]);

disp('Simulation Complete.');
