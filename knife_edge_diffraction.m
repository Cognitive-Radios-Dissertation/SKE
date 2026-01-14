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

k_factor = 4/3;        % Standard atmosphere refraction
Re = 6371e3;           % Earth Radius (m)
Re_eff = k_factor * Re; % Effective Earth Radius

% --- Terrain Definition ---
% We create a Gaussian hill to act as the obstacle
% Hill centered at 5 km (5000 m), height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

tx_x = 0;
tx_terrain_h = get_terrain_height(tx_x);
tx_y = tx_terrain_h + h_tx_agl; % Absolute height relative to datum

for i = 1:length(rx_distances)
    d = rx_distances(i);

    rx_x = d;
    rx_terrain_h = get_terrain_height(rx_x);
    rx_y = rx_terrain_h + h_rx_agl; % Absolute height relative to datum

    % 1. Free Space Path Loss (FSPL)
    dist_3d = sqrt((rx_x - tx_x)^2 + (rx_y - tx_y)^2);
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction Loss

    % Check terrain points between Tx and Rx
    num_check_points = ceil(d / 10); % Check every ~10m
    if num_check_points < 100
        num_check_points = 100; % Ensure sufficient resolution
    end
    x_check = linspace(tx_x, rx_x, num_check_points);

    % Exclude endpoints
    if length(x_check) > 2
        x_check = x_check(2:end-1);

        % Terrain height at check points
        y_terrain_check = get_terrain_height(x_check);

        % Earth Curvature "Bulge"
        % The bulge height relative to the chord connecting x=0 and x=d (at datum level)
        % h_bulge = x * (d - x) / (2 * Re_eff)
        earth_bulge = (x_check .* (d - x_check)) ./ (2 * Re_eff);

        % Effective obstacle height (Terrain + Bulge)
        y_obstacle = y_terrain_check + earth_bulge;

        % Line of Sight (LOS) calculation
        % Straight line between Tx and Rx in the "flattened" earth model (where earth is curved)
        % y - y1 = m * (x - x1)
        slope = (rx_y - tx_y) / (rx_x - tx_x);
        y_los_check = tx_y + slope .* (x_check - tx_x);

        % Calculate height h of obstacle above LOS
        % h is positive if the obstacle blocks the LOS
        h_vec = y_obstacle - y_los_check;

        % Distances from obstacle to Tx (d1) and Rx (d2)
        d1_vec = x_check - tx_x;
        d2_vec = rx_x - x_check;

        % Calculate Fresnel-Kirchhoff diffraction parameter v (nu)
        % v = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        nu_vec = h_vec .* sqrt((2/lambda) .* ((1./d1_vec) + (1./d2_vec)));

        % Find the maximum nu (the dominant obstacle)
        nu_max = max(nu_vec);

        % Calculate Diffraction Loss using exact Fresnel Integrals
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

% Subplot 2: Terrain Profile with LOS (for Max Distance)
subplot(2, 1, 2);
x_full = linspace(0, max_dist, 1000);
y_terrain_full = get_terrain_height(x_full);
earth_bulge_full = (x_full .* (max_dist - x_full)) ./ (2 * Re_eff);
y_effective_full = y_terrain_full + earth_bulge_full;

% Area plot for effective terrain
area(x_full/1000, y_effective_full, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2]);
hold on;
plot(x_full/1000, y_terrain_full, 'g--', 'LineWidth', 1); % Show original terrain too

% Plot Tx
plot(tx_x/1000, tx_y, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
text(tx_x/1000, tx_y + 30, 'Tx', 'HorizontalAlignment', 'center');

% Plot Rx at max distance
rx_x_demo = max_dist;
rx_h_demo = get_terrain_height(rx_x_demo);
rx_y_demo = rx_h_demo + h_rx_agl;
plot(rx_x_demo/1000, rx_y_demo, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
text(rx_x_demo/1000, rx_y_demo + 30, 'Rx', 'HorizontalAlignment', 'center');

% Draw LOS
line([tx_x/1000, rx_x_demo/1000], [tx_y, rx_y_demo], 'Color', 'r', 'LineStyle', '--');

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Effective Terrain Profile (Max Distance) w/ Earth Curvature');
legend('Effective Terrain (w/ Bulge)', 'Original Terrain', 'Location', 'best');
ylim([-10, max(y_effective_full) + 150]);

% --- Helper Functions ---

function L_d = calculate_fresnel_loss(nu)
    % Calculates diffraction loss using exact Fresnel integrals
    % Loss dB = -20 * log10( | (1+j)/2 * integral(exp(-j*pi*t^2/2), nu, inf) | )

    if nu < -5
        % For large negative nu (clear LOS), loss approaches 0 dB
        % The integral approaches (1-j), so factor approaches 1.
        L_d = 0;
        return;
    end

    % Define the integrand
    fun = @(t) exp(-1j * pi * t.^2 / 2);

    % Calculate integral from nu to Infinity
    % MATLAB's integral function is accurate and robust
    try
        F_int = integral(fun, nu, Inf);
    catch
        % Fallback for potential numerical issues (rare)
        % Split into 0..Inf minus 0..nu
        % int(0, Inf) = 0.5 - 0.5j
        val_inf = 0.5 - 0.5j;
        val_nu = integral(fun, 0, nu);
        F_int = val_inf - val_nu;
    end

    % Calculate the complex field strength ratio relative to free space
    % E/E0 = (1+j)/2 * F_int
    field_ratio = ((1+1j)/2) * F_int;

    % Calculate Loss in dB
    L_d = -20 * log10(abs(field_ratio));

    % Ensure non-negative loss (physically loss shouldn't be negative gain here
    % unless we are talking about constructive interference, which gives negative loss dB.
    % However, path loss usually implies "attenuation".
    % In knife edge diffraction, you CAN have gain (up to ~6 dB) in the lit region due to constructive interference.
    % "Path Loss" is usually defined as a positive number representing attenuation.
    % If L_d is negative, it means signal is stronger than free space.
    % The user asked for "Path Loss".
    % Total Path Loss = Free Space Loss + Diffraction Loss.
    % If Diffraction Loss is -3 dB, it reduces the total path loss.
    % So we keep the sign.

    % NOTE: Usually "Loss" > 0 means attenuation.
    % If the signal is boosted, "Loss" is negative.
end
