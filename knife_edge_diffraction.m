% Single Knife Edge Diffraction Simulation over Terrain
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
% Includes Earth Curvature Correction (k=4/3)
% Uses exact Fresnel Integrals for diffraction loss

clear; clc; close all;

% --- Parameters ---
f_MHz = 970;
f = f_MHz * 1e6;       % Frequency in Hz
c = 3e8;               % Speed of light (m/s)
lambda = c / f;        % Wavelength (m)

h_tx_agl = 52.0;       % Transmitter height above ground (m)
h_rx_agl = 2.4;        % Receiver height above ground (m)

max_dist = 10000;      % Simulation distance (m)
step_dist = 20;        % Step size for receiver position (m)

% Earth Parameters
R_e = 6371e3;          % Earth radius in meters
k_factor = 4/3;        % Standard atmosphere refraction
R_eff = k_factor * R_e; % Effective Earth radius

% --- Terrain Definition ---
% Gaussian hill centered at 5 km, height 100 m, width 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Fresnel Integral Functions ---
% Using numerical integration
fresnelC = @(v) integral(@(t) cos(pi*t.^2/2), 0, v);
fresnelS = @(v) integral(@(t) sin(pi*t.^2/2), 0, v);

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));

tx_x = 0;
tx_y_terrain = get_terrain_height(tx_x);
tx_y = tx_y_terrain + h_tx_agl;

fprintf('Starting simulation for %d points...\n', length(rx_distances));

% Variables for plotting geometry of the last point
last_x_check = [];
last_y_obs_eff = [];
last_y_los = [];
last_tx_y = 0;
last_rx_y = 0;
last_y_terrain = [];

for i = 1:length(rx_distances)
    d = rx_distances(i); % Total link distance

    rx_x = d;
    rx_y_terrain = get_terrain_height(rx_x);
    rx_y = rx_y_terrain + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    dist_3d = sqrt((rx_x - tx_x)^2 + (rx_y - tx_y)^2);
    % FSPL (dB) = 20 log10(d) + 20 log10(f) + 20 log10(4pi/c)
    % 20 log10(d_km) + 20 log10(f_MHz) + 32.44
    fspl_losses(i) = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction Loss with Earth Curvature

    % Check terrain points between Tx and Rx
    num_check_points = 1000;
    x_check = linspace(tx_x, rx_x, num_check_points);

    % Remove endpoints to ensure we look at obstacles between Tx and Rx
    if length(x_check) > 2
        x_check = x_check(2:end-1);

        y_terrain_check = get_terrain_height(x_check);

        % Calculate Earth curvature bulge at each point x relative to the chord
        % Bulge height h = x * (d - x) / (2 * R_eff)
        d1_vec = x_check - tx_x;
        d2_vec = rx_x - x_check;
        h_bulge = (d1_vec .* d2_vec) / (2 * R_eff);

        % Effective obstruction height (Terrain + Bulge)
        y_obs_effective = y_terrain_check + h_bulge;

        % LOS line (straight chord between Tx and Rx)
        slope = (rx_y - tx_y) / (rx_x - tx_x);
        y_los_check = tx_y + slope .* (x_check - tx_x);

        % Vertical clearance h (positive if obstruction blocks LOS)
        h_vec = y_obs_effective - y_los_check;

        % Fresnel-Kirchhoff parameter v
        nu_vec = h_vec .* sqrt((2/lambda) .* ((1./d1_vec) + (1./d2_vec)));

        % Find the dominant obstacle (max v)
        [nu_max, idx_max] = max(nu_vec);

        % Calculate Diffraction Loss J(v) using Fresnel integrals
        C_v = fresnelC(nu_max);
        S_v = fresnelS(nu_max);

        % Complex diffraction coefficient F(v)
        % F(v) = (1+j)/2 * [ (0.5 - C(v)) - j(0.5 - S(v)) ]
        term_real = 0.5 - C_v;
        term_imag = 0.5 - S_v;
        F_complex = ((1 + 1i)/2) * (term_real - 1i * term_imag);

        L_d = -20 * log10(abs(F_complex));

        % Save geometry for the longest path (last iteration)
        if i == length(rx_distances)
            last_x_check = x_check;
            last_y_obs_eff = y_obs_effective;
            last_y_los = y_los_check;
            last_tx_y = tx_y;
            last_rx_y = rx_y;
            last_y_terrain = y_terrain_check;
        end

    else
        L_d = 0;
    end

    diffraction_losses(i) = L_d;
    path_losses(i) = fspl_losses(i) + L_d;
end

% --- Plotting ---
figure('Position', [100, 100, 1000, 800]);

% 1. Path Loss vs Distance
subplot(2, 1, 1);
plot(rx_distances/1000, path_losses, 'b-', 'LineWidth', 2);
hold on;
plot(rx_distances/1000, fspl_losses, 'k--', 'LineWidth', 1.5);
grid on;
xlabel('Distance (km)');
ylabel('Path Loss (dB)');
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz, Tx=' num2str(h_tx_agl) 'm, Rx=' num2str(h_rx_agl) 'm)']);
legend('Total Path Loss (FSPL + Diffraction)', 'Free Space Path Loss', 'Location', 'best');

% 2. Geometry of the Longest Link (Terrain + Earth Curvature)
subplot(2, 1, 2);

% Plot Original Terrain
x_full = linspace(0, max_dist, 1000);
y_terr_full = get_terrain_height(x_full);
area(x_full/1000, y_terr_full, 'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'none', 'DisplayName', 'True Terrain');
hold on;

% Plot Effective Terrain (with Earth Bulge)
if ~isempty(last_x_check)
    % Pad with endpoints for plotting continuity
    plot_x = [0, last_x_check, max_dist];

    % Recalculate bulge for plotting endpoints (should be 0)
    % Actually simpler to just reuse the terrain height at endpoints since bulge is 0
    plot_y_eff = [get_terrain_height(0), last_y_obs_eff, get_terrain_height(max_dist)];

    plot(plot_x/1000, plot_y_eff, 'g-', 'LineWidth', 2, 'DisplayName', 'Effective Terrain (k=4/3)');

    % Plot LOS Line
    plot([0, max_dist/1000], [last_tx_y, last_rx_y], 'r--', 'LineWidth', 1.5, 'DisplayName', 'LOS Path');
end

% Plot Tx and Rx
plot(0, last_tx_y, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b', 'DisplayName', 'Tx');
plot(max_dist/1000, last_rx_y, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r', 'DisplayName', 'Rx');

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Link Geometry @ Max Distance (Showing Effective Earth Curvature)');
legend('Location', 'best');
ylim([min(y_terr_full)-50, max([last_y_obs_eff, last_tx_y, last_rx_y])+100]);

disp('Done.');
