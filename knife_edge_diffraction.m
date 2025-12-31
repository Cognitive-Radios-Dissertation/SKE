% Single Knife Edge Diffraction Simulation over Terrain
%
% This script calculates the path loss for a wireless link over a terrain
% profile. It accounts for:
% 1. Free Space Path Loss (FSPL)
% 2. Knife-Edge Diffraction Loss (Single Obstacle) using exact Fresnel Integrals
% 3. Earth Curvature (Effective Earth Radius, k-factor = 4/3)
%
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
% Terrain: Gaussian Hill

clear; clc; close all;

% --- Physical Constants & Parameters ---
f_MHz = 970;
f = f_MHz * 1e6;       % Frequency in Hz
c = 3e8;               % Speed of light (m/s)
lambda = c / f;        % Wavelength (m)

% Earth Geometry
R_earth_actual = 6371e3;    % Actual Earth Radius (m)
k_factor = 4/3;             % Standard atmospheric refraction
R_e = k_factor * R_earth_actual; % Effective Earth Radius (m)

% Antenna Heights
h_tx_agl = 52.0;       % Transmitter height above ground (m)
h_rx_agl = 2.4;        % Receiver height above ground (m)

% Simulation Range
max_dist = 10000;      % Simulation distance (m) (10 km)
step_dist = 100;       % Step size for receiver position (m)

% --- Terrain Definition ---
% Synthetic terrain: Gaussian hill centered at 5 km
% Height: 100 m, Width (std dev proxy): 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation Loop ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

% Transmitter Position (fixed)
tx_x = 0;
tx_y_terrain = get_terrain_height(tx_x);
% In the "flat earth" model with curved rays (or equivalently curved earth),
% we typically treat x as arc length.
% Heights are relative to sea level/reference geoid.
tx_y = tx_y_terrain + h_tx_agl;

fprintf('Running simulation for %d points...\n', length(rx_distances));

for i = 1:length(rx_distances)
    d = rx_distances(i); % Total link distance

    % Receiver Position
    rx_x = d;
    rx_y_terrain = get_terrain_height(rx_x);
    rx_y = rx_y_terrain + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    % Using the slant distance
    dist_3d = sqrt((rx_x - tx_x)^2 + (rx_y - tx_y)^2); % Flat earth approx for distance is fine for < 100km
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction with Earth Curvature
    % We need to identify the dominant obstacle.
    % We scan the path between Tx and Rx to find the point with the maximum
    % diffraction parameter nu.

    % Define points to check along the path
    num_check_points = ceil(d / 10); % Resolution ~10m
    if num_check_points < 10
        num_check_points = 10;
    end
    x_check = linspace(tx_x, rx_x, num_check_points);

    % Exclude Tx and Rx points to avoid singularities
    x_check = x_check(2:end-1);

    if isempty(x_check)
        L_d = 0;
    else
        % Calculate Earth Curvature Bulge
        % h_bulge = (d1 * d2) / (2 * R_e)
        % d1 = x, d2 = d - x
        h_bulge = (x_check .* (d - x_check)) ./ (2 * R_e);

        % Terrain height at check points
        y_terrain_check = get_terrain_height(x_check);

        % Effective Obstacle Height (Terrain + Earth Curvature)
        y_obstacle_eff = y_terrain_check + h_bulge;

        % Line of Sight (LOS) height at check points
        % Linear interpolation between Tx and Rx heights
        % Note: This is the straight line LOS on the "unrolled" earth
        slope = (rx_y - tx_y) / (rx_x - tx_x);
        y_los_check = tx_y + slope .* (x_check - tx_x);

        % Vertical clearance h (positive if obstacle blocks LOS)
        h_clearance = y_obstacle_eff - y_los_check;

        % Distance from obstacle to Tx (d1) and Rx (d2)
        d1_vec = x_check - tx_x;
        d2_vec = rx_x - x_check;

        % Fresnel-Kirchhoff Diffraction Parameter (nu)
        % nu = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        % Using the geometry approximation valid for h << d1, d2
        nu_vec = h_clearance .* sqrt( (2/lambda) .* ( (1./d1_vec) + (1./d2_vec) ) );

        % Find the dominant obstacle (max nu)
        [nu_max, idx_max] = max(nu_vec);

        % 3. Calculate Diffraction Loss using Fresnel Integrals
        % J(nu) = -20 * log10( |F(nu)| )
        % where F(nu) is the complex attenuation factor.
        % F(nu) = ( (1/2 - C(nu)) - i(1/2 - S(nu)) ) * (1+i)/2 ... wait, let's use the magnitude directly.
        % The diffraction loss in dB is:
        % L_d = -20 log10 ( sqrt( ( (1 - C(nu) - S(nu))^2 + (C(nu) - S(nu))^2 ) / 2 ) )
        % Note: C and S are the Fresnel integrals defined as integral from 0 to nu.

        % Compute Fresnel Integrals C(nu) and S(nu)
        % Using numerical integration as 'fresnelc' and 'fresnels' might require toolboxes.
        fun_C = @(t) cos(pi*t.^2/2);
        fun_S = @(t) sin(pi*t.^2/2);

        % Calculate integrals
        % For large positive nu, C and S converge to 0.5.
        % For large negative nu, they converge to -0.5.
        C_val = integral(fun_C, 0, nu_max);
        S_val = integral(fun_S, 0, nu_max);

        % Complex attenuation factor A_d
        % A_d = (1+i)/2 * [ (0.5 - C) - i(0.5 - S) ] for integral nu to infinity
        % A_d_mag = |A_d| = 1/sqrt(2) * sqrt( (0.5 - C)^2 + (0.5 - S)^2 ) is not quite right because of the prefactor?
        % Let's use the standard formula from ITU-R P.526 or similar:
        % J(v) = -20 log10( sqrt( [1 - C(v) - S(v)]^2 + [C(v) - S(v)]^2 ) / 2 )
        % This assumes the integral limits definition. Let's verify.
        % The received field E = E0 * F(v) * exp(...)
        % |F(v)| = | S_complex(v) | where S_complex is the Cornu spiral vector from v to infinity.
        % The distance from v to the convergence point (0.5, 0.5).
        % dist^2 = (0.5 - C(v))^2 + (0.5 - S(v))^2
        % |E/E0| = dist / (dist from -infinity to infinity which is sqrt(2)*0.5? No)
        % The free space value corresponds to integration from -infinity to infinity.
        % The semi-infinite screen blocks -infinity to v (or v to infinity).
        % Let's stick to the classic formula:
        % Loss(dB) = -20 log10( F_diff )
        % F_diff = sqrt( ( (1/2 - C_val)^2 + (1/2 - S_val)^2 ) ) / (1/sqrt(2)) ?
        % No, free space integration is from -inf to +inf which gives (1+i). Mag sqrt(2).
        % Knife edge integration is v to +inf. Result (1+i)/2 * [(0.5-C)-i(0.5-S)].
        % Mag = 1/sqrt(2) * sqrt( (0.5-C)^2 + (0.5-S)^2 ).
        % Ratio |E/E_free| = ( 1/sqrt(2) * sqrt(...) ) / (1) ?
        % Wait, if v -> -infinity (no obstruction), C->-0.5, S->-0.5.
        % (0.5 - (-0.5))^2 = 1. (0.5 - (-0.5))^2 = 1. Sqrt(2).
        % 1/sqrt(2) * sqrt(2) = 1. Loss = 0 dB. Correct.
        % So the formula is:
        % Attenuation = sqrt( (0.5 - C_val)^2 + (0.5 - S_val)^2 ) / sqrt(2)
        % Or simplified: 0.5 * sqrt( (1 - 2*C_val)^2 + (1 - 2*S_val)^2 ) ? No.

        attenuation_linear = sqrt( (0.5 - C_val)^2 + (0.5 - S_val)^2 ) * sqrt(1/2); % Wait, * sqrt(2) to normalize?
        % Let's re-derive check for v->-inf:
        % term = sqrt( (0.5 - -0.5)^2 + ... ) = sqrt(1+1) = sqrt(2).
        % We want result 1. So we multiply by 1/sqrt(2).

        attenuation_linear = sqrt( (0.5 - C_val)^2 + (0.5 - S_val)^2 ) / sqrt(2);

        L_d = -20 * log10(attenuation_linear);
    end

    path_losses(i) = L_fs + L_d;
    diffraction_losses(i) = L_d;
    fspl_losses(i) = L_fs;
end

% --- Visualization ---
figure('Position', [100, 100, 1000, 800]);

% Subplot 1: Path Loss Analysis
subplot(2, 1, 1);
plot(rx_distances/1000, path_losses, 'b-', 'LineWidth', 2);
hold on;
plot(rx_distances/1000, fspl_losses, 'k--', 'LineWidth', 1.5);
grid on;
xlabel('Distance (km)');
ylabel('Path Loss (dB)');
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz, k = ' num2str(k_factor, '%.2f') ')']);
legend('Total Path Loss (FSPL + Diffraction)', 'Free Space Path Loss', 'Location', 'best');

% Subplot 2: Path Profile (at max distance)
subplot(2, 1, 2);
% Plotting the geometry for the maximum distance link to visualize the setup
d_max = max(rx_distances);
x_full = linspace(0, d_max, 1000);

% Terrain Height
y_terr = get_terrain_height(x_full);

% Earth Curvature relative to the chord connecting 0 and d_max (for visualization)
% Note: Usually we plot "flattened earth" where rays curve, but here we plot "curved earth" where rays are straight lines?
% Or we plot effective heights. Let's plot effective heights as it shows the clearance best.
% The effective terrain includes the earth bulge.
h_bulge_full = (x_full .* (d_max - x_full)) ./ (2 * R_e);
y_terr_eff = y_terr + h_bulge_full;

area(x_full/1000, y_terr_eff, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2]);
hold on;

% Tx
plot(0, h_tx_agl, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
text(0, h_tx_agl + 50, 'Tx', 'HorizontalAlignment', 'center');

% Rx
rx_final_y = get_terrain_height(d_max) + h_rx_agl + ((d_max * 0) / (2*R_e)); % bulge is 0 at end
% Wait, bulge is 0 at endpoints relative to the chord between them.
% So y_terr_eff at d_max is just y_terr.
plot(d_max/1000, y_terr(end) + h_rx_agl, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
text(d_max/1000, y_terr(end) + h_rx_agl + 50, 'Rx', 'HorizontalAlignment', 'center');

% LOS Line (Straight line on this effective earth plot)
% From (0, Tx_elevation) to (d, Rx_elevation)
% Tx_elevation = terrain(0) + h_tx
% Rx_elevation = terrain(d) + h_rx
plot([0, d_max/1000], [tx_y, rx_y], 'r--', 'LineWidth', 1.5);

grid on;
xlabel('Distance (km)');
ylabel('Effective Height (m)');
title('Effective Terrain Profile (with Earth Curvature k=4/3)');
legend('Effective Terrain', 'Tx', 'Rx', 'LOS', 'Location', 'northwest');
ylim([-50, max(y_terr_eff) + 150]);

disp('Done.');
