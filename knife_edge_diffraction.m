% Single Knife Edge Diffraction Simulation
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
% Model: Fresnel Diffraction with Effective Earth Radius

clear; clc; close all;

% --- Parameters ---
f_MHz = 970;
f = f_MHz * 1e6;       % Frequency in Hz
c = 3e8;               % Speed of light (m/s)
lambda = c / f;        % Wavelength (m)

h_tx_agl = 52.0;       % Transmitter height above ground (m)
h_rx_agl = 2.4;        % Receiver height above ground (m)

k_factor = 4/3;        % Standard atmosphere
R_e = 6371e3;          % Earth radius (m)
R_eff = k_factor * R_e;

max_dist = 10000;      % Simulation distance (m)
step_dist = 100;       % Step size for receiver position (m)

% --- Terrain Definition ---
% Gaussian hill centered at 5 km, height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% Fresnel Integral Functions
% C(x) = integral(cos(pi*t^2/2) dt)
% S(x) = integral(sin(pi*t^2/2) dt)
fun_c = @(t) cos(pi * t.^2 / 2);
fun_s = @(t) sin(pi * t.^2 / 2);

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

tx_x = 0;
tx_y_terrain = get_terrain_height(tx_x);
% Note: Usually we define heights relative to a datum.
% We will assume the "flat earth" x-axis is the datum for terrain definition.
% The earth curvature will be handled as an added "bulge" to the terrain
% when checking LOS clearance.
tx_y = tx_y_terrain + h_tx_agl;

for i = 1:length(rx_distances)
    d = rx_distances(i); % Total link distance

    rx_x = d;
    rx_y_terrain = get_terrain_height(rx_x);
    rx_y = rx_y_terrain + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    dist_3d = sqrt((rx_x - tx_x)^2 + (rx_y - tx_y)^2);
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Diffraction Loss with Earth Curvature

    % Check points between Tx and Rx
    num_check_points = ceil(d / 10);
    if num_check_points < 100; num_check_points = 100; end % Ensure resolution
    x_check = linspace(tx_x, rx_x, num_check_points);

    % Exclude endpoints
    if length(x_check) > 2
        x_check = x_check(2:end-1);

        % Terrain height
        y_terrain_check = get_terrain_height(x_check);

        % Earth Bulge
        % h_bulge = x * (d - x) / (2 * R_eff)
        % x is distance from Tx (assuming Tx at 0)
        d1_vec = x_check;
        d2_vec = d - x_check;
        h_bulge = (d1_vec .* d2_vec) / (2 * R_eff);

        % Effective Obstacle Height (Terrain + Bulge)
        y_effective = y_terrain_check + h_bulge;

        % Line of Sight (LOS) line
        % straight line from Tx to Rx
        slope = (rx_y - tx_y) / (rx_x - tx_x);
        y_los_check = tx_y + slope .* (x_check - tx_x);

        % Vertical clearance h (positive if obstacle is above LOS => Blocked)
        h_vec = y_effective - y_los_check;

        % Fresnel Parameter nu
        % nu = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        nu_vec = h_vec .* sqrt((2/lambda) .* ((1./d1_vec) + (1./d2_vec)));

        % Find dominant obstacle (max nu)
        [nu_max, idx_max] = max(nu_vec);

        % Calculate Diffraction Loss using Fresnel Integrals
        % F(v) = C(v) - i*S(v)
        % Gain = 0.5 - (1+i)/2 * (C(v) - i*S(v))

        % Compute integrals
        C_val = integral(fun_c, 0, nu_max);
        S_val = integral(fun_s, 0, nu_max);

        Complex_Fresnel = C_val - 1i * S_val;
        Gain_Complex = 0.5 - (1 + 1i)/2 * Complex_Fresnel;

        Gain_Mag = abs(Gain_Complex);

        % Convert to dB (Loss is positive)
        % If Gain_Mag is very small, Loss is large.
        if Gain_Mag < 1e-10
            L_d = 200; % Cap at some value
        else
            L_d = -20 * log10(Gain_Mag);
        end

        % If L_d < 0, it means gain (constructive interference), which is possible.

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
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz, Fresnel w/ Earth Curvature)']);
legend('Total Path Loss', 'Free Space Path Loss', 'Location', 'best');

% Subplot 2: Effective Terrain Profile (at Max Distance)
subplot(2, 1, 2);

% For the longest link, show the effective terrain
d_max = max_dist;
x_plot = linspace(0, d_max, 1000);
y_terr_plot = get_terrain_height(x_plot);
h_bulge_plot = (x_plot .* (d_max - x_plot)) / (2 * R_eff);
y_eff_plot = y_terr_plot + h_bulge_plot;

% Plot Effective Terrain
area(x_plot/1000, y_eff_plot, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2]);
hold on;

% Plot Original Terrain (dashed) for reference
plot(x_plot/1000, y_terr_plot, 'g--', 'LineWidth', 1);

% Tx and Rx
rx_y_max = get_terrain_height(d_max) + h_rx_agl;
plot(tx_x/1000, tx_y, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
plot(d_max/1000, rx_y_max, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');

% LOS Line
line([tx_x/1000, d_max/1000], [tx_y, rx_y_max], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1.5);

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Effective Earth Profile (Curved Earth + Terrain) for Max Distance Link');
legend('Effective Terrain', 'Actual Terrain', 'Tx', 'Rx', 'LOS', 'Location', 'best');
ylim([-50, max(y_eff_plot) + 100]);

disp('Simulation Complete.');
