% Single Knife Edge Diffraction Simulation (Exact Fresnel)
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
R_e = 6371e3;          % Earth Radius (m)
k_factor = 4/3;        % Standard atmosphere refraction
R_eff = k_factor * R_e;

% --- Terrain Definition ---
% Gaussian hill: Centered at 5 km, height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
path_losses = zeros(size(rx_distances));
diffraction_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

% Note: Terrain height at Tx is get_terrain_height(0) which is small but non-zero.
% We assume the "Ground" is the terrain surface.
% We work in "Effective Height" coordinates which accounts for Earth Bulge relative to the chord.

for i = 1:length(rx_distances)
    d = rx_distances(i);

    % Tx and Rx coordinates (Flat earth equivalent for endpoints, 0 bulge)
    y_tx = get_terrain_height(0) + h_tx_agl;
    y_rx = get_terrain_height(d) + h_rx_agl;

    % 1. Free Space Path Loss (FSPL)
    % Straight line distance between antennas
    dist_3d = sqrt(d^2 + (y_rx - y_tx)^2);
    L_fs = 32.44 + 20 * log10(dist_3d / 1000.0) + 20 * log10(f_MHz);

    % 2. Knife Edge Diffraction
    % Find dominant obstacle by checking points along the path

    % Check points between Tx and Rx
    num_check_points = max(ceil(d / 10), 10);
    x_check = linspace(0, d, num_check_points);

    % Exclude endpoints to avoid checking Tx/Rx locations themselves
    if length(x_check) > 2
        x_check = x_check(2:end-1);

        % Calculate Earth Bulge
        % h_bulge = x(d-x) / (2 * R_eff)
        h_bulge = (x_check .* (d - x_check)) ./ (2 * R_eff);

        % Effective Terrain Height
        y_terrain_check = get_terrain_height(x_check);
        y_eff = y_terrain_check + h_bulge;

        % Line of Sight (LOS) Equation connecting Tx and Rx
        slope = (y_rx - y_tx) / d;
        y_los = y_tx + slope * x_check;

        % Height of obstacle above LOS (h)
        h_vec = y_eff - y_los;

        % Distances
        d1 = x_check;       % Dist from Tx
        d2 = d - x_check;   % Dist from Rx (approx horizontal)

        % Fresnel Parameter nu
        % nu = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        nu_vec = h_vec .* sqrt( (2/lambda) .* (1./d1 + 1./d2) );

        % Dominant obstacle
        nu_max = max(nu_vec);

        % Exact Fresnel Integral Calculation
        % F(v) = (1+i)/2 * integral(v, inf, exp(-i*pi*t^2/2))
        % We compute the integral using MATLAB's integral function

        % Define integrand
        fun = @(t) exp(-1i * pi * t.^2 / 2);

        % Compute integral
        % Note: integral handles infinite bounds.
        try
            I_val = integral(fun, nu_max, Inf);
        catch
            % Fallback
            I_val = 0;
        end

        % Complex Field Strength Ratio E/E0
        E_ratio = ((1 + 1i) / 2) * I_val;

        % Diffraction Loss (dB)
        % L_d = -20 * log10( |E/E0| )
        L_d = -20 * log10(abs(E_ratio));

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

% Subplot 2: Effective Terrain Profile (for max distance)
subplot(2, 1, 2);
d_final = max_dist;
x_plot = linspace(0, d_final, 1000);
h_bulge_plot = (x_plot .* (d_final - x_plot)) ./ (2 * R_eff);
y_terrain_plot = get_terrain_height(x_plot);
y_eff_plot = y_terrain_plot + h_bulge_plot;

area(x_plot/1000, y_eff_plot, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2]);
hold on;

% Plot Tx and Rx (Effective positions)
y_tx_final = get_terrain_height(0) + h_tx_agl;
y_rx_final = get_terrain_height(d_final) + h_rx_agl;

plot(0, y_tx_final, 'b^', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
text(0, y_tx_final + 20, 'Tx', 'HorizontalAlignment', 'left');

plot(d_final/1000, y_rx_final, 'rv', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
text(d_final/1000, y_rx_final + 20, 'Rx', 'HorizontalAlignment', 'right');

% LOS Line
line([0, d_final/1000], [y_tx_final, y_rx_final], 'Color', 'r', 'LineStyle', '--');

grid on;
xlabel('Distance (km)');
ylabel('Effective Height (m)');
title('Effective Terrain Profile (with Earth Bulge) at Max Distance');
% Adjust ylim to see everything
ylim([min(y_eff_plot)-50, max(y_eff_plot) + 150]);

disp('Simulation Complete.');
