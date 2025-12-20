% Single Knife Edge Diffraction Simulation over Terrain
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
% Includes Effective Earth Radius Correction (k=4/3)
% Uses Exact Fresnel Integrals for Diffraction Loss

clear; clc; close all;

% --- Parameters ---
f_MHz = 970;
f = f_MHz * 1e6;       % Frequency in Hz
c = 299792458;         % Speed of light (m/s)
lambda = c / f;        % Wavelength (m)

h_tx_agl = 52.0;       % Transmitter height above ground (m)
h_rx_agl = 2.4;        % Receiver height above ground (m)

max_dist = 10000;      % Simulation distance (m)
step_dist = 50;        % Step size for receiver position (m)

% Earth Parameters
k_factor = 4/3;             % Standard atmospheric refraction
R_earth = 6371 * 1000;      % Earth radius (m)
Re = k_factor * R_earth;    % Effective Earth Radius (m)

% --- Terrain Definition ---
% Gaussian hill centered at 5 km, height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Fresnel Integral Function ---
% C(x) = integral(0 to x) of cos(pi*t^2/2) dt
% S(x) = integral(0 to x) of sin(pi*t^2/2) dt
% Using error function: C(x) + jS(x) = ((1+1i)/2) * erf(sqrt(pi)/2 * (1-1i) * x)
calc_fresnel = @(x) ((1+1i)/2) .* erf(sqrt(pi)/2 * (1-1i) * x);

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));
v_params = zeros(size(rx_distances));

tx_x = 0;
tx_y_terrain_flat = get_terrain_height(tx_x);

% Note: We perform the simulation by iterating over possible receiver locations.
% For each Rx location, we determine the most significant obstacle (maximum nu)
% along the path, taking into account the effective earth curvature.

for i = 1:length(rx_distances)
    d = rx_distances(i); % Total link distance

    rx_x = d;
    rx_y_terrain_flat = get_terrain_height(rx_x);

    % Heights AGL
    y_tx_abs = tx_y_terrain_flat + h_tx_agl;
    y_rx_abs = rx_y_terrain_flat + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    % Straight line distance in 3D
    dist_3d = sqrt(d^2 + (y_rx_abs - y_tx_abs)^2);
    L_fs = 20 * log10(dist_3d) + 20 * log10(f) - 147.55;

    % 2. Knife Edge Diffraction
    % We need to check points between Tx and Rx
    num_check = 1000; % Higher resolution for accuracy
    x_check = linspace(0, d, num_check);
    x_check = x_check(2:end-1); % Exclude Tx and Rx

    y_terrain_check = get_terrain_height(x_check);

    % Earth Curvature Correction (Bulge)
    % The earth bulge relative to the chord connecting Tx and Rx
    h_earth = (x_check .* (d - x_check)) ./ (2 * Re);

    % Effective obstacle height relative to the chord
    y_obs_effective = y_terrain_check + h_earth;

    % LOS Line height relative to the chord
    % We treat the chord as the x-axis, but we need to account for Tx and Rx elevation differences.
    % We map the problem to a "flat earth with curved rays" equivalent,
    % or "curved earth with straight rays". Here we use curved earth with straight rays.
    % The baseline is the chord.
    % Tx height relative to chord: y_tx_abs (assuming sea level reference for y_tx_abs is valid for small angles)
    % Actually, let's use the geometry where the LOS is a straight line between Tx and Rx points in space.
    % We need the height of the obstacle *above* this line.
    % On a curved earth, the "height above sea level" lines are curved.
    % A straight line cuts through the earth "bulge".
    % So the obstacle height *relative to the chord* is h_terrain + h_bulge.
    % The LOS height *relative to the chord* is a straight line from Tx_elevation to Rx_elevation?
    % No. Tx and Rx are at the ends of the chord.
    % The chord connects (0, R_e + y_tx) and (d_angle, R_e + y_rx) in polar?
    % Let's stick to the parabolic approximation which is standard.
    % h_obs_eff = y_terrain + x(d-x)/(2Re).
    % LOS line connects y_tx_abs at x=0 to y_rx_abs at x=d.
    % This is the standard "flat earth equivalent" approach.

    slope = (y_rx_abs - y_tx_abs) / d;
    y_los = y_tx_abs + slope .* x_check;

    % Vertical clearance h (positive if blocked)
    h_vec = y_obs_effective - y_los;

    % Fresnel Parameter v
    d1 = x_check;
    d2 = d - x_check;
    % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
    nu_vec = h_vec .* sqrt( (2/lambda) .* (1./d1 + 1./d2) );

    % Find max diffraction parameter (Most significant obstacle)
    [nu_max, idx_max] = max(nu_vec);

    v_params(i) = nu_max;

    % 3. Diffraction Loss Calculation using Fresnel Integrals
    % F(v) = (1+j)/2 * [ (0.5 - C(v)) - j(0.5 - S(v)) ]

    fresnel_complex = calc_fresnel(nu_max);
    C_v = real(fresnel_complex);
    S_v = imag(fresnel_complex);

    % Complex attenuation factor
    F_v = ((1+1i)/2) * ( (0.5 - C_v) - 1i * (0.5 - S_v) );

    % Loss in dB
    L_d = -20 * log10(abs(F_v));

    % Physics check: If nu is very negative (clear LOS), loss should be ~0.
    % But Fresnel diffraction predicts oscillations (gain/loss). We keep the physics.

    diffraction_losses(i) = L_d;
    path_losses(i) = L_fs + L_d;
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
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz, Re = 8500 km)']);
legend('Total Path Loss (FSPL + Diffraction)', 'Free Space Path Loss', 'Location', 'best');

% Subplot 2: Terrain Profile
subplot(2, 1, 2);
x_full = linspace(0, max_dist, 1000);
y_terrain_full = get_terrain_height(x_full);

% Plot Terrain
area(x_full/1000, y_terrain_full, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2]);
hold on;

% Plot Tx
plot(tx_x/1000, tx_y_terrain_flat + h_tx_agl, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
text(tx_x/1000, tx_y_terrain_flat + h_tx_agl + 20, 'Tx', 'HorizontalAlignment', 'center');

% Plot Rx at max distance for visualization
rx_x_demo = max_dist;
rx_y_demo = get_terrain_height(rx_x_demo) + h_rx_agl;
plot(rx_x_demo/1000, rx_y_demo, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
text(rx_x_demo/1000, rx_y_demo + 20, 'Rx', 'HorizontalAlignment', 'center');

% Draw LOS line (Flat Earth visualization)
line([tx_x/1000, rx_x_demo/1000], [tx_y_terrain_flat + h_tx_agl, rx_y_demo], 'Color', 'r', 'LineStyle', '--');

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Terrain Profile (Flat Earth Visualization)');
ylim([-10, max(y_terrain_full) + 150]);

disp('Simulation Complete.');
