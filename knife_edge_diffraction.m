% Single Knife Edge Diffraction Simulation over Curved Earth
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
% Model: Single Knife Edge (SKE) with Effective Earth Radius (k=4/3)
% Diffraction: Exact Fresnel Integral formulation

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

R_earth = 6371000;     % Earth Radius (m)
k_factor = 4/3;        % Standard atmosphere refraction
Re = k_factor * R_earth; % Effective Earth Radius

% --- Terrain Definition ---
% Gaussian hill centered at 5 km, height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

tx_x = 0;
% Terrain height at Tx location (usually 0 for this model, but generalizable)
tx_y_terrain_base = get_terrain_height(tx_x);
tx_y_abs = tx_y_terrain_base + h_tx_agl;

fprintf('Running simulation for %d points...\n', length(rx_distances));

for i = 1:length(rx_distances)
    d = rx_distances(i); % Total link distance

    rx_x = d;
    rx_y_terrain_base = get_terrain_height(rx_x);
    rx_y_abs = rx_y_terrain_base + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    % 3D straight line distance
    dist_3d = sqrt((rx_x - tx_x)^2 + (rx_y_abs - tx_y_abs)^2);
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction Loss with Earth Curvature

    % Points to check for obstruction
    num_check_points = ceil(d / 10); % Check every ~10m
    if num_check_points < 10
        num_check_points = 10;
    end

    % Define intermediate points (exclude Tx and Rx)
    x_check = linspace(tx_x, rx_x, num_check_points);
    if length(x_check) > 2
        x_check = x_check(2:end-1);

        % Terrain height at check points
        y_terrain_check = get_terrain_height(x_check);

        % Earth Bulge (Curvature correction)
        % h_bulge = x * (d - x) / (2 * Re)
        % This effectively transforms the curved earth to a flat coordinate system
        % where rays are straight.
        h_bulge = (x_check - tx_x) .* (rx_x - x_check) ./ (2 * Re);

        % Effective Obstacle Height (Terrain + Bulge)
        y_effective = y_terrain_check + h_bulge;

        % Line of Sight (LOS) Equation (Straight line on effective earth)
        % connecting Tx and Rx
        % y_los = y1 + slope * (x - x1)
        slope = (rx_y_abs - tx_y_abs) / (rx_x - tx_x);
        y_los_check = tx_y_abs + slope .* (x_check - tx_x);

        % Vertical clearance h (distance from LOS to obstacle tip)
        % Positive h means obstruction (obstacle above LOS)
        h_vec = y_effective - y_los_check;

        % Fresnel-Kirchhoff diffraction parameter nu (v)
        % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        d1_vec = x_check - tx_x;
        d2_vec = rx_x - x_check;

        % Calculate nu for all points
        term = (1./d1_vec) + (1./d2_vec);
        nu_vec = h_vec .* sqrt((2/lambda) .* term);

        % Find the dominant obstacle (maximum nu)
        nu_max = max(nu_vec);

        % Calculate Diffraction Loss using exact Fresnel Integrals
        L_d = compute_fresnel_loss(nu_max);

    else
        L_d = 0;
    end

    path_losses(i) = L_fs + L_d;
    diffraction_losses(i) = L_d;
    fspl_losses(i) = L_fs;
end

% --- Plotting ---
figure('Position', [100, 100, 1000, 900]);

% 1. Path Loss vs Distance
subplot(2, 1, 1);
plot(rx_distances/1000, path_losses, 'b-', 'LineWidth', 2);
hold on;
plot(rx_distances/1000, fspl_losses, 'k--', 'LineWidth', 1.5);
grid on;
xlabel('Distance (km)');
ylabel('Path Loss (dB)');
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz, Re = 4/3 R_{earth})']);
legend('Total Path Loss (FSPL + SKE)', 'Free Space Path Loss', 'Location', 'best');

% 2. Effective Terrain Profile (for the max distance link)
subplot(2, 1, 2);
d_plot = max_dist;
x_full = linspace(0, d_plot, 1000);
y_terr_full = get_terrain_height(x_full);
h_bulge_full = (x_full) .* (d_plot - x_full) ./ (2 * Re);
y_eff_full = y_terr_full + h_bulge_full;

% Plot Effective Terrain (includes Earth Curvature)
area(x_full/1000, y_eff_full, 'FaceColor', [0.8 0.8 0.8], 'EdgeColor', [0.4 0.4 0.4]);
hold on;
plot(x_full/1000, y_terr_full, 'g--', 'LineWidth', 1); % Original terrain reference

% Plot Tx and Rx
tx_y_plot = tx_y_abs;
rx_y_plot = get_terrain_height(d_plot) + h_rx_agl; % Rx is at effective height 0 relative to bulge at ends

plot(0, tx_y_plot, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
text(0, tx_y_plot + 20, 'Tx', 'HorizontalAlignment', 'left');

plot(d_plot/1000, rx_y_plot, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
text(d_plot/1000, rx_y_plot + 20, 'Rx', 'HorizontalAlignment', 'right');

% Draw LOS Line
line([0, d_plot/1000], [tx_y_plot, rx_y_plot], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1.5);

grid on;
xlabel('Distance (km)');
ylabel('Effective Height (m)');
title('Effective Earth Profile (Max Distance)');
legend('Effective Terrain (with Curvature)', 'Original Terrain (Flat Earth)', 'Location', 'best');
ylim([min(y_terr_full)-50, max(y_eff_full) + 150]);

disp('Simulation Complete.');


% --- Local Functions ---

function L_d = compute_fresnel_loss(nu)
    % Calculates diffraction loss in dB using exact Fresnel integrals
    % L_d = -20 * log10( |F(nu)| ) where F(nu) is the diffraction coefficient.

    % Fresnel Integrals:
    % C(v) = integral from 0 to v of cos(pi*t^2/2) dt
    % S(v) = integral from 0 to v of sin(pi*t^2/2) dt

    % Note: integral() handles scalar bounds efficiently.
    % If nu is large positive (deep shadow), integrals approach 0.5.
    % If nu is large negative (clear LOS), integrals approach -0.5.

    fun_c = @(t) cos(pi*t.^2/2);
    fun_s = @(t) sin(pi*t.^2/2);

    C = integral(fun_c, 0, nu);
    S = integral(fun_s, 0, nu);

    % Complex Diffraction Coefficient relative to free space
    % F = (1+j)/2 * [ (0.5 - C) - j(0.5 - S) ]
    % Magnitude |F| = |(1+j)/2| * |(0.5-C) - j(0.5-S)|
    % |(1+j)/2| = 1/sqrt(2)
    % |(0.5-C) - j(0.5-S)| = sqrt( (0.5-C)^2 + (0.5-S)^2 )

    mag_F = (1/sqrt(2)) * sqrt( (0.5 - C)^2 + (0.5 - S)^2 );

    % Loss in dB is -20 log10(|F|)
    % However, usually we express Loss as a positive number to be added.
    % If |F| < 1 (attenuation), -20log10(|F|) is positive.
    % If |F| > 1 (gain), it is negative.

    val_dB = -20 * log10(mag_F);

    % If the user wants strictly "Path Loss", we typically floor at 0 dB if there's gain.
    % But physically, diffraction fringes exist.
    % We will return the exact value.
    L_d = val_dB;
end
