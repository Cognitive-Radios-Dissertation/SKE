% Single Knife Edge Diffraction Simulation over Terrain
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
% Uses Exact Fresnel Integrals and Effective Earth Radius (k=4/3)

clear; clc; close all;

% --- Parameters ---
f_MHz = 970;
f = f_MHz * 1e6;       % Frequency in Hz
c = 3e8;               % Speed of light (m/s)
lambda = c / f;        % Wavelength (m)

h_tx_agl = 52.0;       % Transmitter height above ground (m)
h_rx_agl = 2.4;        % Receiver height above ground (m)

max_dist = 10000;      % Simulation distance (m)
step_dist = 50;        % Step size for receiver position (m)

% Earth Parameters
R_earth = 6371e3;      % Earth Radius (m)
k_factor = 4/3;        % Effective Earth Radius Factor
R_eff = k_factor * R_earth;

% --- Terrain Definition ---
% Gaussian hill acting as the obstacle
% Hill centered at 5 km (5000 m), height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Fresnel Integral Function ---
% Calculates the complex Fresnel integral F(nu)
% F(nu) = Integral from nu to infinity of exp(-j*pi*t^2/2) dt
% Using MATLAB's integral function.
% C(x) = integral_0^x cos(pi*t^2/2) dt
% S(x) = integral_0^x sin(pi*t^2/2) dt
% F(nu) = [(0.5 - C(nu)) - j(0.5 - S(nu))] * (1+j) / 2 ? No, let's use the direct form or C/S.
% Standard definition relation:
% The complex Fresnel integral is often defined as F_c(nu) = C(nu) - jS(nu).
% Diffraction Loss Ld = -20 log10 | F(nu) | where F(nu) is the diffraction coefficient.
% The field strength ratio E/E0 = F_diff(nu) = (1+j)/2 * [ (0.5 - C(nu)) - j(0.5 - S(nu)) ]
% So |E/E0| = sqrt( (0.5 - C(nu))^2 + (0.5 - S(nu))^2 ) / sqrt(2) * sqrt(2) ?
% Let's verify magnitude: |(1+j)/2| = sqrt(2)/2 = 1/sqrt(2).
% | (0.5 - C) - j(0.5 - S) | = sqrt( (0.5-C)^2 + (0.5-S)^2 )
% So |E/E0| = sqrt( (0.5 - C(nu))^2 + (0.5 - S(nu))^2 ) / sqrt(2) * 2 / 2? No.
% Correct formula: |E/E0| = sqrt( [ (0.5 - C(nu))^2 + (0.5 - S(nu))^2 ] / 2 )
get_fresnel_loss_db = @(nu) calculate_diffraction_loss(nu);


% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

% Pre-calculate terrain for full range for visualization later
x_full_range = 0:10:max_dist;
y_terrain_full_range = get_terrain_height(x_full_range);

fprintf('Starting simulation for %d points...\n', length(rx_distances));

for i = 1:length(rx_distances)
    d = rx_distances(i);

    % Transmitter is at x=0
    tx_x = 0;
    tx_y_terrain = get_terrain_height(tx_x);
    tx_y_abs = tx_y_terrain + h_tx_agl;

    % Receiver is at x=d
    rx_x = d;
    rx_y_terrain = get_terrain_height(rx_x);
    rx_y_abs = rx_y_terrain + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    dist_3d = sqrt((rx_x - tx_x)^2 + (rx_y_abs - tx_y_abs)^2);
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction
    % We need to identify the dominant obstacle.
    % We use the "Effective Earth Radius" model.
    % This effectively curves the earth upward by h = (d1 * d2) / (2 * k * Re) relative to the chord.
    % Alternatively, we can project everything onto a flat earth where the earth surface curves.

    % Let's sample points between Tx and Rx
    num_check = 200;
    x_check = linspace(tx_x, rx_x, num_check);

    % Avoid checking exactly at Tx or Rx
    x_check = x_check(2:end-1);

    if isempty(x_check)
        L_d = 0;
    else
        y_terrain_check = get_terrain_height(x_check);

        % Calculate Earth Bulge at these points
        % The bulge is relative to the straight chord connecting sea-level at Tx and Rx
        % But strictly, the "terrain" is defined relative to sea level.
        % We need to check LOS relative to the "Curved Earth" geometry.
        % The standard method:
        % Corrected Height H_c = H_terrain + H_earth_curvature - H_los
        % where H_earth_curvature approx x * (d - x) / (2 * k * Re)
        % This effectively "bulges" the terrain up towards the LOS.

        earth_bulge = (x_check .* (d - x_check)) ./ (2 * k_factor * R_earth);

        y_terrain_effective = y_terrain_check + earth_bulge;

        % Calculate LOS line between Tx and Rx (straight line in this corrected geometry)
        % Slope of LOS
        slope = (rx_y_abs - tx_y_abs) / (rx_x - tx_x);
        y_los = tx_y_abs + slope .* (x_check - tx_x);

        % Clearance height h (distance from LOS to obstacle tip)
        % Positive h means obstruction.
        h_vec = y_terrain_effective - y_los;

        % Distances
        d1_vec = x_check - tx_x;
        d2_vec = rx_x - x_check;

        % Diffraction parameter nu
        % nu = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        val_term = (2/lambda) .* ((1./d1_vec) + (1./d2_vec));
        nu_vec = h_vec .* sqrt(val_term);

        % Find dominant obstacle (max nu)
        [nu_max, idx_max] = max(nu_vec);

        % Calculate Diffraction Loss using exact Fresnel Integrals
        L_d = get_fresnel_loss_db(nu_max);
    end

    path_losses(i) = L_fs + L_d;
    diffraction_losses(i) = L_d;
    fspl_losses(i) = L_fs;
end

% --- Visualization ---
figure('Position', [100, 100, 1000, 900]);

% 1. Path Loss vs Distance
subplot(2, 1, 1);
plot(rx_distances/1000, path_losses, 'b-', 'LineWidth', 2);
hold on;
plot(rx_distances/1000, fspl_losses, 'k--', 'LineWidth', 1.5);
grid on;
xlabel('Distance (km)');
ylabel('Path Loss (dB)');
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz, k = ' num2str(k_factor, '%.2f') ')']);
legend('Total Path Loss (FSPL + Diffraction)', 'Free Space Path Loss', 'Location', 'best');

% 2. Geometry of the Max Distance Link
subplot(2, 1, 2);
d_demo = max_dist;
x_demo = linspace(0, d_demo, 500);
y_terr_demo = get_terrain_height(x_demo);

% Earth bulge for this specific link (d_demo)
bulge_demo = (x_demo .* (d_demo - x_demo)) ./ (2 * k_factor * R_earth);
y_eff_demo = y_terr_demo + bulge_demo;

% Tx/Rx positions
tx_y_abs = get_terrain_height(0) + h_tx_agl;
rx_y_abs = get_terrain_height(d_demo) + h_rx_agl;

% Plot Effective Terrain (includes Earth curvature)
area(x_demo/1000, y_eff_demo, 'FaceColor', [0.8 0.8 0.8], 'EdgeColor', [0.5 0.5 0.5], 'DisplayName', 'Effective Terrain (w/ Earth Bulge)');
hold on;

% Plot Original Terrain (for reference, though strictly less useful in this "flattened" view)
plot(x_demo/1000, y_terr_demo, 'g--', 'LineWidth', 1, 'DisplayName', 'True Terrain Elevation');

% Plot LOS
plot([0, d_demo/1000], [tx_y_abs, rx_y_abs], 'r--', 'LineWidth', 2, 'DisplayName', 'Line of Sight');

% Plot Tx and Rx
plot(0, tx_y_abs, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
plot(d_demo/1000, rx_y_abs, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title(['Effective Geometry at Max Distance (' num2str(d_demo/1000) ' km)']);
legend('Location', 'best');
axis tight;
% Add some headroom
yl = ylim;
ylim([yl(1), yl(2) + 50]);


% --- Local Functions ---

function L_dB = calculate_diffraction_loss(nu)
    % Calculates diffraction loss in dB using exact Fresnel integrals

    % Fresnel integrals C(nu) and S(nu)
    % MATLAB integral function is robust
    fun_c = @(t) cos(pi * t.^2 / 2);
    fun_s = @(t) sin(pi * t.^2 / 2);

    C = zeros(size(nu));
    S = zeros(size(nu));

    % Loop or arrayfun to handle vector nu if necessary,
    % though integral usually wants scalar limits or explicit ArrayValued.
    % For robustness we loop (simulation is fast enough).
    for k = 1:numel(nu)
        C(k) = integral(fun_c, 0, nu(k));
        S(k) = integral(fun_s, 0, nu(k));
    end

    % Field strength ratio |E/E0|
    % |E/E0| = sqrt( ((1/2) - C)^2 + ((1/2) - S)^2 ) / sqrt(2) ?
    % No, the factor is 0.5 * sqrt(2) * ...
    % Let's stick to the derivation:
    % F(nu) = (1+j)/2 * [ (0.5 - C) - j(0.5 - S) ]
    % |F| = |(1+j)/2| * |(0.5-C) - j(0.5-S)|
    %     = (sqrt(2)/2) * sqrt( (0.5-C)^2 + (0.5-S)^2 )
    %     = sqrt( ( (0.5-C)^2 + (0.5-S)^2 ) / 2 )

    field_strength_norm = sqrt( ((0.5 - C).^2 + (0.5 - S).^2) / 2 );

    % Convert to dB
    % Loss is usually defined as positive dB value to be added to path loss
    L_dB = -20 * log10(field_strength_norm);

    % Theoretical path loss cannot be less than 0 (gain > 1) in this simple model?
    % Actually, diffraction gain is possible (up to 6dB in constructive interference),
    % but usually we clamp for simple path loss models or accept the oscillation.
    % The user asked for "Path Loss", so we keep the sign correct.
    % If L_dB is negative, it means signal enhancement (constructive interference).
    % We will return the raw value.
end
