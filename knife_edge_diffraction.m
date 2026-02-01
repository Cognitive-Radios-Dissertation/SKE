% Single Knife Edge Diffraction Simulation over Terrain
% Using Exact Fresnel Integral and Effective Earth Radius
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m

clear; clc; close all;

% --- Parameters ---
f_MHz = 970;
f_Hz = f_MHz * 1e6;
c_mps = 3e8;
lambda_m = c_mps / f_Hz;

h_tx_agl_m = 52.0;
h_rx_agl_m = 2.4;

max_dist_m = 10000;
step_dist_m = 100;

% Earth Parameters
R_e_km = 6371;
R_e_m = R_e_km * 1e3;
k_factor = 4/3;
R_eff_m = k_factor * R_e_m;

% --- Terrain Definition ---
% Gaussian hill centered at 5 km, height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Simulation ---
rx_distances_m = 100:step_dist_m:max_dist_m;
path_losses_dB = zeros(size(rx_distances_m));
diffraction_losses_dB = zeros(size(rx_distances_m));
fspl_losses_dB = zeros(size(rx_distances_m));

tx_x_m = 0;
tx_terrain_m = get_terrain_height(tx_x_m);
% Tx height is relative to the ground at x=0
h_tx_abs_m = tx_terrain_m + h_tx_agl_m;

% Define Fresnel Integral Function integrand
fresnel_integrand = @(t) exp(-1i * pi * t.^2 / 2);

fprintf('Running simulation for %d points...\n', length(rx_distances_m));

for i = 1:length(rx_distances_m)
    d_m = rx_distances_m(i);

    rx_x_m = d_m;
    rx_terrain_m = get_terrain_height(rx_x_m);
    h_rx_abs_m = rx_terrain_m + h_rx_agl_m;

    % 1. Free Space Path Loss (FSPL)
    % Distance is the slant range
    dist_3d_m = sqrt((rx_x_m - tx_x_m)^2 + (h_rx_abs_m - h_tx_abs_m)^2);
    L_fs_dB = 20 * log10(dist_3d_m) + 20 * log10(f_Hz) + 20 * log10(4 * pi / c_mps) - 0;
    % Note: The formula above gives FSPL in dB.
    % 20log10(d) + 20log10(f) + 20log10(4pi/c)
    % For d=1000, f=970e6:
    % 60 + 179.7 + (-147.5) = 92.2 dB. Checks out.

    % 2. Diffraction Loss Calculation
    % We need to find the dominant obstacle.

    % Check points between Tx and Rx
    % We check finely enough to catch the peak
    num_check = 500;
    x_check_m = linspace(tx_x_m, rx_x_m, num_check);

    % Remove endpoints (Tx and Rx)
    x_check_m = x_check_m(2:end-1);

    if isempty(x_check_m)
        L_d_dB = 0;
    else
        % A. Effective Earth Bulge
        % Bulge height relative to the chord connecting Tx-ground and Rx-ground?
        % No, standard method:
        % h_bulge = x * (d - x) / (2 * R_eff)
        % This is the height of the curved earth above the straight chord connecting x=0 and x=d.
        h_bulge_m = (x_check_m .* (d_m - x_check_m)) ./ (2 * R_eff_m);

        % B. Effective Terrain Height
        % We add the bulge to the terrain height to simulate the curvature
        z_terrain_check_m = get_terrain_height(x_check_m);
        z_eff_m = z_terrain_check_m + h_bulge_m;

        % C. LOS Line
        % The LOS is a straight line between Tx and Rx in this "flat earth, curved terrain" model.
        % We need to be careful about the reference frame.
        % The "zero" reference is the chord connecting x=0,z=0 and x=d,z=0.
        % Tx is at x=0, z = h_tx_agl + terrain(0). (But terrain(0)=0 usually, or whatever it is).
        % Actually, if we use the chord between x=0 and x=d as the x-axis:
        % The terrain is z_terrain + bulge.
        % The Tx is at x=0, z_tx = z_eff(0) + h_tx_agl? No.
        % z_eff(0) = z_terrain(0) + 0.
        % So yes.

        % Tx and Rx coordinates in this frame:
        z_tx_eff_m = get_terrain_height(tx_x_m) + h_tx_agl_m; % Bulge is 0 at x=0
        z_rx_eff_m = get_terrain_height(rx_x_m) + h_rx_agl_m; % Bulge is 0 at x=d

        % LOS height at x_check
        slope = (z_rx_eff_m - z_tx_eff_m) / (rx_x_m - tx_x_m);
        z_los_m = z_tx_eff_m + slope .* (x_check_m - tx_x_m);

        % D. Clearance h (Obstacle height above LOS)
        % h is defined positive if the obstacle blocks the LOS (Terrain > LOS)
        h_clearance_m = z_eff_m - z_los_m;

        % E. Fresnel Parameter nu
        % nu = h * sqrt( 2 * (d1 + d2) / (lambda * d1 * d2) )
        % d1 = x, d2 = d - x
        d1_m = x_check_m - tx_x_m;
        d2_m = rx_x_m - x_check_m;

        nu_vec = h_clearance_m .* sqrt( (2 * (d1_m + d2_m)) ./ (lambda_m .* d1_m .* d2_m) );

        % Find dominant obstacle (max nu)
        [nu_max, idx_max] = max(nu_vec);

        % F. Calculate Diffraction Loss using Fresnel Integral
        % F(nu) = 0.5 - (1+j)/2 * integral(0 to nu)
        % Using MATLAB's integral function

        % integral function can be slow if called many times.
        % But here we call it once per Rx distance step (100 times total).
        % That is acceptable.

        try
            int_val = integral(fresnel_integrand, 0, nu_max);
            F_nu = 0.5 - (1+1i)/2 * int_val;
            loss_linear = abs(F_nu);

            if loss_linear < 1e-10
                loss_linear = 1e-10; % Avoid log(0)
            end
            L_d_dB = -20 * log10(loss_linear);
        catch
            warning('Integration failed at d=%f', d_m);
            L_d_dB = 0;
        end
    end

    fspl_losses_dB(i) = L_fs_dB;
    diffraction_losses_dB(i) = L_d_dB;
    path_losses_dB(i) = L_fs_dB + L_d_dB;
end

% --- Plotting ---
figure('Position', [100, 100, 1000, 800]);

% Subplot 1: Path Loss
subplot(2, 1, 1);
plot(rx_distances_m/1000, path_losses_dB, 'b-', 'LineWidth', 2);
hold on;
plot(rx_distances_m/1000, fspl_losses_dB, 'k--', 'LineWidth', 1.5);
grid on;
xlabel('Distance (km)');
ylabel('Path Loss (dB)');
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz)']);
legend('Total Path Loss (SKE)', 'Free Space Path Loss', 'Location', 'best');

% Subplot 2: Geometry for Max Distance
subplot(2, 1, 2);

% Re-calculate geometry for the final point to plot it
d_plot = max_dist_m;
x_plot = linspace(0, d_plot, 1000);
h_bulge_plot = (x_plot .* (d_plot - x_plot)) ./ (2 * R_eff_m);
z_terrain_plot = get_terrain_height(x_plot);
z_eff_plot = z_terrain_plot + h_bulge_plot;

% LOS
z_tx_eff = get_terrain_height(0) + h_tx_agl_m;
z_rx_eff = get_terrain_height(d_plot) + h_rx_agl_m;
z_los_plot = z_tx_eff + ((z_rx_eff - z_tx_eff)/d_plot) .* x_plot;

% Plot Effective Terrain
area(x_plot/1000, z_eff_plot, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.2 0.5 0.2]);
hold on;

% Plot Original Terrain (dashed) to show bulge effect
plot(x_plot/1000, z_terrain_plot, 'k:', 'LineWidth', 1);

% Plot LOS
plot(x_plot/1000, z_los_plot, 'r--', 'LineWidth', 1.5);

% Plot Tx and Rx
plot(0, z_tx_eff, 'b^', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
plot(d_plot/1000, z_rx_eff, 'rv', 'MarkerSize', 8, 'MarkerFaceColor', 'r');

text(0, z_tx_eff+20, 'Tx', 'HorizontalAlignment', 'right');
text(d_plot/1000, z_rx_eff+20, 'Rx', 'HorizontalAlignment', 'left');

grid on;
xlabel('Distance (km)');
ylabel('Effective Height (m)');
title('Effective Earth Profile (Terrain + Earth Bulge)');
legend('Effective Terrain', 'Original Terrain', 'Line of Sight', 'Location', 'best');
ylim([min(z_terrain_plot)-50, max(z_eff_plot)+100]);

disp('Simulation Complete.');
