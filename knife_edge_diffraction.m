% Single Knife Edge Diffraction Simulation over Terrain
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
%
% This script implements a physical optics model for single knife-edge diffraction
% using Fresnel integrals and accounts for Earth curvature (Effective Earth Radius).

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

% Earth Geometry
Re = 6371e3;           % Earth Radius (m)
k_factor = 4/3;        % Standard atmosphere refraction
Re_eff = k_factor * Re;% Effective Earth Radius

% --- Terrain Definition ---
% Gaussian hill centered at 5 km, height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));
v_params = zeros(size(rx_distances));

tx_x = 0;
tx_y_terrain = get_terrain_height(tx_x);
% In the flat-earth transformation, we add curvature to the terrain.
% But for coordinate consistency, let's define heights relative to the geoid (flat line + bulge).
% Actually, the standard method for single knife edge over curved earth is:
% 1. Calculate geometry (d1, d2, h) taking curvature into account.
% 2. Calculate v.
% 3. Calculate loss.
%
% Height of obstacle effective = h_terrain + h_bulge
% h_bulge = (d1 * d2) / (2 * Re_eff)
%
% This assumes the baseline connects Tx and Rx at "sea level".
% But Tx and Rx are at different locations.
%
% Let's stick to the "Parabolic Earth" model where we adjust terrain height:
% y_eff(x) = y_terrain(x) + x * (d_total - x) / (2 * Re_eff) ???
% No, the bulge depends on the specific link length d_total.
%
% Correct approach for each Rx position d:
% We look at the profile from 0 to d.
% The reference line is the chord connecting sea-level at 0 and sea-level at d.
% The earth surface (sea level) bulges by h_bulge(x) = x(d-x)/(2*Re_eff).
% The terrain sits on top of this bulge.
% So y_obstacle_absolute(x) = y_terrain(x) + x*(d-x)/(2*Re_eff).
% The LOS line connects Tx (at 0, h_tx + y_terrain(0)) and Rx (at d, h_rx + y_terrain(d)).
% Note: y_terrain(0) and y_terrain(d) are usually 0 if it's just a hill in the middle,
% but here we have a function.

for i = 1:length(rx_distances)
    d = rx_distances(i);

    % Receiver coordinates
    rx_x = d;
    rx_y_terrain = get_terrain_height(rx_x);

    % Transmitter coordinates
    % tx_x is 0
    % tx_y_terrain is calculated once

    % 1. Free Space Path Loss (FSPL)
    % Distance is approximately d (horizontal) for path loss purposes
    % strictly sqrt(d^2 + (h_tx-h_rx)^2), but d >> h usually.
    dist_3d = sqrt(d^2 + ( (rx_y_terrain+h_rx_agl) - (tx_y_terrain+h_tx_agl) )^2);
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction
    % Discretize path to find the dominant obstacle
    num_pts = 1000;
    x_vec = linspace(0, d, num_pts);

    % Effective Terrain Height (accounting for Earth Curvature)
    % The earth bulges up relative to the straight chord connecting sea-level(0) and sea-level(d)
    h_bulge = (x_vec .* (d - x_vec)) / (2 * Re_eff);
    y_terrain_vec = get_terrain_height(x_vec);
    y_effective_vec = y_terrain_vec + h_bulge;

    % Define Tx and Rx positions in this effective coordinate system
    % Tx is at x=0. Height is Terrain(0) + Tx_AGL. (Bulge is 0 at endpoints)
    y_tx_eff = y_terrain_vec(1) + h_tx_agl;

    % Rx is at x=d. Height is Terrain(d) + Rx_AGL.
    y_rx_eff = y_terrain_vec(end) + h_rx_agl;

    % LOS Line
    slope = (y_rx_eff - y_tx_eff) / d;
    y_los_vec = y_tx_eff + slope * x_vec;

    % Calculate clearance h (vertical distance from LOS to obstacle)
    % h > 0 means obstacle is above LOS (blocked)
    h_clearance_vec = y_effective_vec - y_los_vec;

    % Calculate Fresnel parameter v for each point
    % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
    d1_vec = x_vec;
    d2_vec = d - x_vec;

    % Avoid division by zero at endpoints
    valid_idx = 2:length(x_vec)-1;

    v_vec = zeros(size(x_vec));
    v_vec(valid_idx) = h_clearance_vec(valid_idx) .* ...
        sqrt( (2/lambda) * ( (1./d1_vec(valid_idx)) + (1./d2_vec(valid_idx)) ) );

    % The dominant knife edge is the one with the maximum v
    [v_max, idx_max] = max(v_vec(valid_idx));

    % If there is no obstacle extending above the minimal Fresnel zone,
    % or if we just want the max v (even if negative), that's the dominant constraint.

    % Calculate Diffraction Loss using Fresnel Integrals
    % L_d(v) = -20 log10 | F(v) |
    % where F(v) is the complex attenuation factor

    L_d = calculate_fresnel_loss(v_max);

    path_losses(i) = L_fs + L_d;
    diffraction_losses(i) = L_d;
    fspl_losses(i) = L_fs;
    v_params(i) = v_max;
end

% --- Plotting ---
figure('Position', [100, 100, 1000, 900]);

% 1. Path Loss vs Distance
subplot(3, 1, 1);
plot(rx_distances/1000, path_losses, 'b-', 'LineWidth', 2);
hold on;
plot(rx_distances/1000, fspl_losses, 'k--', 'LineWidth', 1.5);
grid on;
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz)']);
xlabel('Distance (km)');
ylabel('Loss (dB)');
legend('Total Path Loss (FSPL + Diffraction)', 'Free Space Path Loss', 'Location', 'Best');

% 2. Diffraction Loss vs Distance (to see the "Fresnel thing" effect)
subplot(3, 1, 2);
plot(rx_distances/1000, diffraction_losses, 'r-', 'LineWidth', 2);
grid on;
title('Diffraction Loss (using Fresnel Integrals)');
xlabel('Distance (km)');
ylabel('Diffraction Loss (dB)');

% 3. Physical Geometry for Max Distance
subplot(3, 1, 3);
% Recalculate geometry for max_dist for plotting
d = max_dist;
x_plot = linspace(0, d, 1000);
h_bulge = (x_plot .* (d - x_plot)) / (2 * Re_eff);
y_terr = get_terrain_height(x_plot);
y_eff = y_terr + h_bulge;

% Fill area for effective terrain
area(x_plot/1000, y_eff, 'FaceColor', [0.6 0.8 0.6], 'EdgeColor', 'none');
hold on;
plot(x_plot/1000, y_eff, 'g-', 'LineWidth', 1.5); % Effective terrain outline
plot(x_plot/1000, y_terr, 'k:', 'LineWidth', 1);  % Actual terrain (flat earth ref)

% Plot Tx and Rx
y_tx_p = y_terr(1) + h_tx_agl; % At x=0, bulge=0
y_rx_p = y_terr(end) + h_rx_agl; % At x=d, bulge=0

plot(0, y_tx_p, 'b^', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
plot(d/1000, y_rx_p, 'rv', 'MarkerSize', 8, 'MarkerFaceColor', 'r');

% LOS Line
line([0, d/1000], [y_tx_p, y_rx_p], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1.5);

% Plot Earth Curvature Base (just to visualize the bulge magnitude)
plot(x_plot/1000, h_bulge, 'k-.', 'LineWidth', 0.5);

grid on;
title('Effective Path Geometry (with Earth Curvature k=4/3)');
xlabel('Distance (km)');
ylabel('Height (m)');
legend('Effective Terrain', 'Eff. Profile', 'Actual Terrain', 'Tx', 'Rx', 'LOS', 'Earth Bulge', 'Location', 'Best');
ylim([min(0, min(y_terr)-10), max(y_eff) + 100]);


% --- Helper Functions ---

function L_d = calculate_fresnel_loss(v)
    % Calculates diffraction loss using exact Fresnel integrals

    % C(v) = integral from 0 to v of cos(pi*t^2/2) dt
    % S(v) = integral from 0 to v of sin(pi*t^2/2) dt
    % Matlab's 'fresnelc' and 'fresnels' are not always available in base,
    % so we use 'integral' function.

    calc_C = @(x) integral(@(t) cos(pi*t.^2/2), 0, x);
    calc_S = @(x) integral(@(t) sin(pi*t.^2/2), 0, x);

    C = calc_C(v);
    S = calc_S(v);

    % The complex diffraction coefficient F_diff is:
    % F_diff = (1+j)/2 * [ (0.5 - C) - j*(0.5 - S) ]
    % Loss = -20 log10 |F_diff|

    % Real and Imaginary parts of the term in brackets:
    term_real = 0.5 - C;
    term_imag = -(0.5 - S); % Note the negative sign from -j*(...)

    % Magnitude squared of the bracket term
    mag_sq_bracket = term_real^2 + term_imag^2;

    % Magnitude of (1+j)/2 is 1/sqrt(2)
    % Total Magnitude = (1/sqrt(2)) * sqrt(mag_sq_bracket)
    %                 = sqrt(mag_sq_bracket / 2)

    F_mag = sqrt(mag_sq_bracket / 2);

    % Path Loss in dB
    L_d = -20 * log10(F_mag);

    % Note: L_d can be negative (gain) in some regions due to constructive interference.
end
