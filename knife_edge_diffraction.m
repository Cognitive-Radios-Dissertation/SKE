% Single Knife Edge Diffraction Simulation over Terrain
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
% Uses Exact Fresnel Integrals and Effective Earth Radius Model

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

% Earth Geometry
R_e = 6371e3;          % Earth Radius (m)
k_factor = 4/3;        % Standard atmosphere refraction
R_eff = k_factor * R_e;

% --- Terrain Definition ---
% Gaussian hill acting as the obstacle
% Hill centered at 5 km (5000 m), height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

tx_x = 0;
tx_y_terrain = get_terrain_height(tx_x);
tx_y = tx_y_terrain + h_tx_agl;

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
    % Identify the dominant obstacle (knife edge)

    % Check points between Tx and Rx
    num_check_points = ceil(d / 10); % Resolution ~10m
    if num_check_points < 10
        num_check_points = 10;
    end
    x_check = linspace(tx_x, rx_x, num_check_points);

    % Exclude endpoints
    if length(x_check) > 2
        x_check = x_check(2:end-1);

        % Terrain height
        y_terrain_check = get_terrain_height(x_check);

        % Earth Bulge (Parabolic approximation)
        % h_bulge = (d1 * d2) / (2 * k * Re)
        % d1 = x_check, d2 = d - x_check
        h_bulge = (x_check .* (d - x_check)) ./ (2 * R_eff);

        % Effective Terrain Height (Terrain + Earth Bulge)
        y_effective = y_terrain_check + h_bulge;

        % Line of Sight (LOS) Equation
        slope = (rx_y - tx_y) / (rx_x - tx_x);
        y_los_check = tx_y + slope .* (x_check - tx_x);

        % Clearance height h (Obstacle height relative to LOS)
        % h is positive if obstacle blocks LOS
        h_vec = y_effective - y_los_check;

        % Distances
        d1_vec = x_check - tx_x;
        d2_vec = rx_x - x_check;

        % Fresnel-Kirchhoff diffraction parameter v (nu)
        nu_vec = h_vec .* sqrt((2/lambda) .* ((1./d1_vec) + (1./d2_vec)));

        % Find maximum nu (dominant obstacle)
        nu_max = max(nu_vec);

        % Calculate Diffraction Loss using Fresnel Integrals
        L_d = calculate_fresnel_loss(nu_max);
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
legend('Total Path Loss', 'Free Space Path Loss', 'Location', 'best');

% Subplot 2: Geometry for Maximum Distance
subplot(2, 1, 2);
x_full = linspace(0, max_dist, 1000);
y_terrain_full = get_terrain_height(x_full);

% Calculate Earth Bulge for the max distance path
h_bulge_full = (x_full .* (max_dist - x_full)) ./ (2 * R_eff);
y_effective_full = y_terrain_full + h_bulge_full;

% Plot Effective Terrain
area(x_full/1000, y_effective_full, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2]);
hold on;
plot(x_full/1000, y_terrain_full, 'g--', 'LineWidth', 1); % Original terrain

% Plot Tx
plot(tx_x/1000, tx_y, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
text(tx_x/1000, tx_y + 20, 'Tx', 'HorizontalAlignment', 'center');

% Plot Rx at max distance
rx_x_demo = max_dist;
rx_y_demo = get_terrain_height(rx_x_demo) + h_rx_agl;
% Note: On effective earth plot, Rx height is relative to the "curved" baseline (which is now flat),
% but usually we plot everything relative to the straight line chord logic or just show effective profile.
% Here, since we added bulge to terrain, the "flat" x-axis is NOT sea level, it's the chord?
% No, the standard way is: Flatten the earth -> Terrain goes up. LOS is straight.
% So Rx is at terrain + h_rx.
plot(rx_x_demo/1000, rx_y_demo, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
text(rx_x_demo/1000, rx_y_demo + 20, 'Rx', 'HorizontalAlignment', 'center');

% Draw LOS
line([tx_x/1000, rx_x_demo/1000], [tx_y, rx_y_demo], 'Color', 'r', 'LineStyle', '--');

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Effective Terrain Profile (with Earth Bulge)');
legend('Effective Terrain', 'True Terrain', 'Location', 'best');
ylim([-50, max(y_effective_full) + 150]);

disp('Simulation Complete.');

% --- Local Functions ---

function L_d = calculate_fresnel_loss(nu)
    % Calculates Diffraction Loss using Fresnel Integrals
    % L_d = -20 * log10( |F(nu)| )
    % where F(nu) is the complex attenuation factor.

    if nu < -5
        % Deep in the lit region, loss oscillates around 0 (gain)
        % For numerical stability we can use the integral, but strictly speaking:
        % J(v) -> 0 as v -> -infinity
        L_d = 0;
        % However, to show the "physical" interference pattern in the lit region
        % we should compute it.
    end

    % Fresnel Integrals C(nu) and S(nu)
    % C(x) = integral(cos(pi*t^2/2), 0, x)
    % S(x) = integral(sin(pi*t^2/2), 0, x)

    % Use integral function (vectorized support is tricky with integral, so scalar)
    fun_c = @(t) cos(pi*t.^2/2);
    fun_s = @(t) sin(pi*t.^2/2);

    C = integral(fun_c, 0, nu);
    S = integral(fun_s, 0, nu);

    % Complex Attenuation Factor F(nu)
    % F(nu) = (1+i)/2 * [ (0.5 - C) - i(0.5 - S) ]
    % Magnitude |F(nu)| = sqrt( ((0.5 - C)^2 + (0.5 - S)^2) / 2 )

    mag_F = sqrt(((0.5 - C)^2 + (0.5 - S)^2) / 2);

    % Loss in dB
    % Loss is defined as positive dB value subtracted from signal (or added to loss path)
    % Gain is when mag_F > 1.
    % Standard def: L_diff = -20 log10(|F|)

    L_d = -20 * log10(mag_F);

    % Ensure no negative loss (gain) if user expects strict "Loss",
    % but physically there IS gain (constructive interference) in the lit region.
    % The user asked for "good physical", so we keep the gain (negative loss).
end
