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

k_factor = 4/3;        % Effective Earth Radius Factor
R_e_true = 6371e3;     % True Earth Radius (m)
R_e = k_factor * R_e_true; % Effective Earth Radius (m)

max_dist = 10000;      % Simulation distance (m)
step_dist = 100;       % Step size for receiver position (m)

% --- Terrain Definition ---
% Gaussian hill centered at 5 km, height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Fresnel Integral Helper Functions ---
% Computes C(nu) and S(nu) using MATLAB's integral function
% C(x) = integral from 0 to x of cos(pi*t^2/2) dt
% S(x) = integral from 0 to x of sin(pi*t^2/2) dt
calc_C = @(nu) integral(@(t) cos(pi * t.^2 / 2), 0, nu);
calc_S = @(nu) integral(@(t) sin(pi * t.^2 / 2), 0, nu);

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

tx_x = 0;
tx_y_terrain = get_terrain_height(tx_x);
tx_y_abs = tx_y_terrain + h_tx_agl; % Absolute height if earth was flat (datum)

fprintf('Running simulation... \n');

for i = 1:length(rx_distances)
    d = rx_distances(i);

    rx_x = d;
    rx_y_terrain = get_terrain_height(rx_x);
    rx_y_abs = rx_y_terrain + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    % distance is approximately horizontal distance d for path loss calc at large distances
    % but we use slant range
    dist_3d = sqrt(d^2 + (rx_y_abs - tx_y_abs)^2);
    L_fs = 20*log10(dist_3d) + 20*log10(f) + 20*log10(4*pi/c);

    % 2. Knife Edge Diffraction Loss with Earth Curvature

    % Check terrain points between Tx and Rx to find dominant obstacle
    num_check_points = 500; % Higher resolution for checking
    x_check = linspace(tx_x, rx_x, num_check_points);

    % Exclude endpoints
    x_check = x_check(2:end-1);

    if ~isempty(x_check)
        y_terrain_check = get_terrain_height(x_check);

        % --- Geometry Handling with Earth Curvature ---
        % We calculate the "Earth Bulge" at each point x along the path.
        % h_bulge(x) = (d1 * d2) / (2 * R_e)
        % where d1 = x - tx_x, d2 = rx_x - x

        d1_vec = x_check - tx_x;
        d2_vec = rx_x - x_check;

        h_bulge = (d1_vec .* d2_vec) / (2 * R_e);

        % The effective height of the terrain including earth curvature
        % relative to the chord connecting Tx and Rx on a flat map
        y_effective_terrain = y_terrain_check + h_bulge;

        % Line of Sight (LOS) height at x assuming flat earth geometry for the ray
        % (Since we added curvature to the terrain, the ray is a straight line)
        slope = (rx_y_abs - tx_y_abs) / (rx_x - tx_x);
        y_los_check = tx_y_abs + slope .* (x_check - tx_x);

        % Vertical clearance H (positive if obstacle is above LOS)
        h_clearance = y_effective_terrain - y_los_check;

        % Calculate Fresnel-Kirchhoff diffraction parameter v (nu)
        % nu = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        nu_vec = h_clearance .* sqrt((2/lambda) .* ((1./d1_vec) + (1./d2_vec)));

        % Find the maximum nu (the dominant obstacle)
        [nu_max, idx_max] = max(nu_vec);

        % Calculate Exact Diffraction Loss using Fresnel Integrals
        % J(v) = -20 * log10( |F(v)| )
        % F(v) = (1+j)/2 * [ (0.5 - C(v)) - j(0.5 - S(v)) ]
        % Magnitude |F(v)| = 1/sqrt(2) * sqrt( (0.5-C(v))^2 + (0.5-S(v))^2 )
        % Loss(dB) = -20 * log10( |F(v)| )

        % We use the max nu for the single knife edge calculation
        v_curr = nu_max;

        % Calculate Fresnel Integrals
        C_v = calc_C(v_curr);
        S_v = calc_S(v_curr);

        % Calculate Magnitude of field strength ratio
        mag_F = (1/sqrt(2)) * sqrt( (0.5 - C_v)^2 + (0.5 - S_v)^2 );

        % Diffraction Loss in dB (Loss is positive quantity)
        L_d = -20 * log10(mag_F);

        % Ensure loss is not negative (gain) which can happen with this formula for very negative nu
        % theoretically it oscillates around 0 dB for LOS.
        % Typically we care about the loss relative to free space.
        % If L_d < 0, it means slight constructive interference (gain).
        % We record it as is, or clamp to 0 if strictly loss is desired.
        % Standard is to keep it to show interference pattern.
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
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz, k=' num2str(k_factor, '%.2f') ')']);
legend('Total Path Loss', 'Free Space Path Loss', 'Location', 'best');

% Subplot 2: Terrain Profile with Geometry (for max distance)
subplot(2, 1, 2);

% Re-calculate geometry for max distance to visualize
d_plot = max_dist;
x_full = linspace(0, d_plot, 1000);
y_terr = get_terrain_height(x_full);

% Calculate Earth Bulge for visualization
d1_p = x_full - tx_x;
d2_p = d_plot - x_full;
h_b_p = (d1_p .* d2_p) / (2 * R_e);
y_terr_eff = y_terr + h_b_p;

% Plot Effective Terrain (Terrain + Earth Bulge)
area(x_full/1000, y_terr_eff, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2]);
hold on;

% Plot Actual Terrain (dashed)
plot(x_full/1000, y_terr, 'k:', 'LineWidth', 1);

% Tx and Rx Points (using effective heights for straight-line ray visualization)
rx_y_final_eff = get_terrain_height(d_plot) + h_rx_agl + 0; % Bulge is 0 at endpoints relative to chord
tx_y_final_eff = tx_y_abs + 0;

plot(tx_x/1000, tx_y_final_eff, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
text(tx_x/1000, tx_y_final_eff + 20, 'Tx', 'HorizontalAlignment', 'center');

plot(d_plot/1000, rx_y_final_eff, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
text(d_plot/1000, rx_y_final_eff + 20, 'Rx', 'HorizontalAlignment', 'center');

% Draw LOS Line
line([tx_x/1000, d_plot/1000], [tx_y_final_eff, rx_y_final_eff], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1.5);

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Effective Path Geometry (Curved Earth -> Straight Ray)');
legend('Effective Terrain', 'Actual Terrain', 'Tx', 'Rx', 'LOS Ray', 'Location', 'best');
ylim([-50, max(y_terr_eff) + 100]);

fprintf('Simulation finished.\n');
