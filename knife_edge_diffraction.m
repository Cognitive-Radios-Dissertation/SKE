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

% Earth Parameters
R_e = 6371e3;          % Earth radius in meters
k_factor = 4/3;        % Standard atmosphere refraction
R_eff = k_factor * R_e;% Effective Earth Radius

% --- Terrain Definition ---
% We create a Gaussian hill to act as the obstacle
% Hill centered at 5 km (5000 m), height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Fresnel Integral Function ---
% Exact calculation of diffraction loss using Fresnel integrals
% Loss(v) = -20 * log10( | F(v) | )
% where F(v) = ((1+i)/2) * integral(exp(-i*pi*t^2/2), v, inf)
calculate_fresnel_loss = @(v) -20 * log10(abs( ((1+1i)/2) * ...
    integral(@(t) exp(-1i*pi*t.^2/2), v, Inf) ));

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));
los_clearances = zeros(size(rx_distances)); % Store max clearance/blockage

% Tx is at x=0
tx_x = 0;
% Tx height: Terrain at 0 (base) + Tower Height
% Note: In the "bulge" model relative to the chord, the base height is 0 at endpoints.
% But the terrain function defines the "flat earth" profile.
% We will treat the terrain function as the elevation above sea level (or reference geoid).
tx_y_terrain = get_terrain_height(tx_x);
tx_y_abs = tx_y_terrain + h_tx_agl;

for i = 1:length(rx_distances)
    d = rx_distances(i);

    rx_x = d;
    rx_y_terrain = get_terrain_height(rx_x);
    rx_y_abs = rx_y_terrain + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    dist_3d = sqrt((rx_x - tx_x)^2 + (rx_y_abs - tx_y_abs)^2); % Straight line distance
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction Loss with Earth Curvature

    % We need to find the point with maximum diffraction parameter v (nu)
    % Check terrain points between Tx and Rx
    num_check_points = ceil(d / 10);
    if num_check_points < 10
        num_check_points = 10;
    end
    x_check = linspace(tx_x, rx_x, num_check_points);

    % Exclude endpoints
    if length(x_check) > 2
        x_check = x_check(2:end-1);

        % Terrain height at check points (above reference geoid)
        y_terrain_check = get_terrain_height(x_check);

        % Calculate Earth Bulge at each check point relative to the chord connecting
        % sea-level at Tx (x=0) and sea-level at Rx (x=d)
        % Bulge height h_b = x * (d-x) / (2 * R_eff)
        earth_bulge = (x_check .* (d - x_check)) ./ (2 * R_eff);

        % Effective obstacle height relative to the sea-level chord
        % This combines the physical terrain height and the earth curvature bulge
        y_obstacle_eff = y_terrain_check + earth_bulge;

        % Effective Tx and Rx heights relative to the sea-level chord
        % Since bulge is 0 at endpoints:
        y_tx_eff = tx_y_abs; % = y_terrain(0) + h_tx_agl + 0
        y_rx_eff = rx_y_abs; % = y_terrain(d) + h_rx_agl + 0

        % Line of Sight (LOS) height at check points
        % This is the straight line connecting effective Tx and Rx positions
        slope = (y_rx_eff - y_tx_eff) / (rx_x - tx_x);
        y_los_check = y_tx_eff + slope .* (x_check - tx_x);

        % Calculate height h of obstacle above LOS
        % h is positive if the obstacle blocks the LOS (obstacle above LOS line)
        h_vec = y_obstacle_eff - y_los_check;

        % Store max h for information
        [max_h, max_idx] = max(h_vec);
        los_clearances(i) = max_h;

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

        % Ensure loss is not negative (gain) due to numerical noise,
        % although Fresnel integral can show slight gain (< 6dB) in deep LOS (interference fringes).
        % Standard KED curves usually flatten at 0 for v < -something,
        % but strictly physically, there are oscillations.
        % We will keep the physical oscillations as requested ("good physical").
        if L_d < 0
             L_d = 0; % Clamp negative loss (gain) for simplified Path Loss plots usually, but let's keep it real?
                      % User asked for "good physical". Real physics has constructive interference.
                      % However, usually "Path Loss" implies L > 0.
                      % Let's clamp to 0 to avoid confusion in standard path loss plots.
                      L_d = 0;
        end

        % Actually, let's allow small negative values (gain) to show the fringes if they exist?
        % For single knife edge, max gain is around 1.2 dB.
        % Let's clamp it to 0 for a cleaner "Loss" graph, as is standard practice in link budget tools.
        if L_d < 0
            L_d = 0;
        end

    else
        L_d = 0;
        los_clearances(i) = -999;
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
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz, k = ' num2str(k_factor, '%.2f') ')']);
legend('Total Path Loss', 'Free Space Path Loss', 'Location', 'best');

% Subplot 2: Terrain Profile with LOS (for max distance)
subplot(2, 1, 2);
x_full = linspace(0, max_dist, 1000);
y_terrain_full = get_terrain_height(x_full);

% Calculate Earth Bulge for the max distance view
% We visualize the curvature relative to the chord connecting start and end
earth_bulge_full = (x_full .* (max_dist - x_full)) ./ (2 * R_eff);
y_effective_terrain = y_terrain_full + earth_bulge_full;

% Plot effective terrain (Curved Earth equivalent)
area(x_full/1000, y_effective_terrain, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2]);
hold on;
plot(x_full/1000, y_terrain_full, 'g:', 'LineWidth', 1); % Original flat terrain reference

% Plot Tx
plot(tx_x/1000, tx_y_abs, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
text(tx_x/1000, tx_y_abs + 20, 'Tx', 'HorizontalAlignment', 'center');

% Plot Rx at max distance
rx_x_demo = max_dist;
rx_y_demo = get_terrain_height(rx_x_demo) + h_rx_agl; % + bulge(d)=0
plot(rx_x_demo/1000, rx_y_demo, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
text(rx_x_demo/1000, rx_y_demo + 20, 'Rx', 'HorizontalAlignment', 'center');

% Draw LOS
line([tx_x/1000, rx_x_demo/1000], [tx_y_abs, rx_y_demo], 'Color', 'r', 'LineStyle', '--');

grid on;
xlabel('Distance (km)');
ylabel('Effective Height (m)');
title('Effective Terrain Profile (Curved Earth, k=4/3)');
legend('Effective Terrain (with Bulge)', 'Original Terrain (Flat Ref)', 'Tx', 'Rx', 'LOS');
ylim([-10, max(y_effective_terrain) + 100]);

disp('Simulation Complete.');
