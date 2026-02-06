% Single Knife Edge Diffraction Simulation over Terrain
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m
% Physics: Includes Earth Bulge (k=4/3) and Exact Fresnel Integration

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

% Earth Constants for Effective Earth Radius Model
R_earth = 6371e3;      % Earth radius (m)
k_factor = 4/3;        % Standard atmosphere refraction
R_eff = k_factor * R_earth;

% --- Terrain Definition ---
% Gaussian hill centered at 5 km, height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

tx_x = 0;
% For the base terrain height at Tx (assuming x=0 is start of terrain profile)
tx_y_terrain = get_terrain_height(tx_x);

% Note: Tx/Rx heights are AGL (Above Ground Level).
% In the flat earth model with bulge added, the "ground" is the terrain line.

for i = 1:length(rx_distances)
    d = rx_distances(i); % Total link distance

    % Rx Position
    rx_x = d;
    rx_y_terrain = get_terrain_height(rx_x);

    % --- 1. Free Space Path Loss (FSPL) ---
    % Standard FSPL formula using 3D distance
    % Height difference for FSPL uses actual heights (without bulge effect for distance)
    % but usually approximating with horizontal d is fine for terrestrial.
    % We'll use the hypotenuse.
    delta_h = (rx_y_terrain + h_rx_agl) - (tx_y_terrain + h_tx_agl);
    dist_3d = sqrt(d^2 + delta_h^2);
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % --- 2. Knife Edge Diffraction with Earth Bulge ---

    % We define check points along the path to find the dominant obstacle
    num_check_points = ceil(d / 10);
    if num_check_points < 10
        num_check_points = 10;
    end
    x_check = linspace(0, d, num_check_points);

    % Remove Tx and Rx points to avoid division by zero
    x_check = x_check(2:end-1);

    if ~isempty(x_check)
        % Terrain height at check points
        y_terrain_check = get_terrain_height(x_check);

        % Calculate Earth Bulge
        % h_bulge = x * (d - x) / (2 * R_eff)
        % This bulge is added to the terrain elevation to simulate earth curvature
        % interfering with the straight LOS line.
        h_bulge = (x_check .* (d - x_check)) ./ (2 * R_eff);

        % Effective Terrain Height
        y_eff_terrain = y_terrain_check + h_bulge;

        % Line of Sight (LOS) Line Calculation
        % Defined by Tx point and Rx point (which are "above" the curved earth)
        % In this model (curved earth -> flat earth + bulge), Tx and Rx are at
        % their AGL + Terrain Height (relative to the chord endpoints).
        % However, strictly speaking, Tx and Rx are also shifted by bulge if we reference a flat plane,
        % but the standard "Earth Bulge" method usually fixes Tx and Rx at x=0 and x=d on the datum line
        % and curves the earth up.
        % So:
        y_tx_eff = tx_y_terrain + h_tx_agl; % Bulge at x=0 is 0
        y_rx_eff = rx_y_terrain + h_rx_agl; % Bulge at x=d is 0

        % LOS height at x_check
        slope = (y_rx_eff - y_tx_eff) / d;
        y_los_check = y_tx_eff + slope .* x_check;

        % Calculate obstruction height h relative to LOS
        % h is positive if obstacle (effective terrain) is above LOS
        h_vec = y_eff_terrain - y_los_check;

        % Fresnel-Kirchhoff parameter v (nu)
        % d1 = x_check, d2 = d - x_check
        d1_vec = x_check;
        d2_vec = d - x_check;

        nu_vec = h_vec .* sqrt((2/lambda) .* ((1./d1_vec) + (1./d2_vec)));

        % Find dominant obstacle (max nu)
        nu_max = max(nu_vec);

        % --- Exact Fresnel Integral Calculation ---
        % F(v) = ((1+j)/2) * integral(exp(-j*pi*t^2/2), v, inf)
        % Using identity: integral(..., v, inf) = integral(..., 0, inf) - integral(..., 0, v)
        % integral(..., 0, inf) = (1-j)/2
        % So F(v) = ((1+j)/2) * [ (1-j)/2 - (C(v) - jS(v)) ]
        %         = ((1+j)/2) * [ (0.5 - C(v)) - j(0.5 - S(v)) ]

        % Compute Fresnel Integrals C(v) and S(v)
        % Using MATLAB's integral function
        % integral function requires scalar bounds, but nu_max is scalar here.

        fun_c = @(t) cos(pi * t.^2 / 2);
        fun_s = @(t) sin(pi * t.^2 / 2);

        C_val = integral(fun_c, 0, nu_max);
        S_val = integral(fun_s, 0, nu_max);

        term1 = 0.5 - C_val;
        term2 = 0.5 - S_val;

        F_complex = ((1+1i)/2) * (term1 - 1i * term2);

        % Diffraction Loss in dB
        % L_d = -20 * log10(|F|)
        L_d = -20 * log10(abs(F_complex));

    else
        L_d = 0;
    end

    path_losses(i) = L_fs + L_d;
    diffraction_losses(i) = L_d;
    fspl_losses(i) = L_fs;
end

% --- Plotting ---
figure('Position', [100, 100, 1000, 900]);

% Subplot 1: Path Loss
subplot(2, 1, 1);
plot(rx_distances/1000, path_losses, 'b-', 'LineWidth', 2);
hold on;
plot(rx_distances/1000, fspl_losses, 'k--', 'LineWidth', 1.5);
grid on;
xlabel('Distance (km)');
ylabel('Path Loss (dB)');
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz, k = ' num2str(k_factor, '%.2f') ')']);
legend('Total Path Loss (FSPL + Diffraction)', 'Free Space Path Loss', 'Location', 'best');

% Subplot 2: Terrain Profile with LOS (at max distance)
subplot(2, 1, 2);
d_plot = max_dist;
x_full = linspace(0, d_plot, 1000);
y_terr = get_terrain_height(x_full);

% Calculate bulge for visualization
h_bulge_plot = (x_full .* (d_plot - x_full)) ./ (2 * R_eff);
y_eff_plot = y_terr + h_bulge_plot;

% Area plot for effective terrain
area(x_full/1000, y_eff_plot, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2]);
hold on;
plot(x_full/1000, y_terr, 'k:', 'LineWidth', 1); % Original terrain

% Plot Tx
tx_y_plot = get_terrain_height(0) + h_tx_agl;
plot(0, tx_y_plot, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
text(0, tx_y_plot + 30, 'Tx', 'HorizontalAlignment', 'left');

% Plot Rx
rx_y_plot = get_terrain_height(d_plot) + h_rx_agl;
plot(d_plot/1000, rx_y_plot, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
text(d_plot/1000, rx_y_plot + 30, 'Rx', 'HorizontalAlignment', 'right');

% Draw LOS
line([0, d_plot/1000], [tx_y_plot, rx_y_plot], 'Color', 'r', 'LineStyle', '--', 'LineWidth', 1.5);

grid on;
xlabel('Distance (km)');
ylabel('Height (m)');
title('Effective Earth Profile (Terrain + Earth Bulge) for Max Distance Link');
legend('Effective Terrain', 'True Terrain', 'Tx', 'Rx', 'LOS', 'Location', 'best');
ylim([-10, max(y_eff_plot) + 100]);

disp('Simulation Complete.');
disp(['Max Diffraction Loss encountered: ' num2str(max(diffraction_losses)) ' dB']);
