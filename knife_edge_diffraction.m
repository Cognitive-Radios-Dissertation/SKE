% Single Knife Edge Diffraction Simulation over Terrain
% Uses Exact Fresnel Integrals and Effective Earth Radius (k-factor)
% Frequency: 970 MHz
% Tx Height: 52 m
% Rx Height: 2.4 m

clear; clc; close all;

% --- Parameters ---
f_MHz = 970;
f = f_MHz * 1e6;          % Frequency in Hz
c = 3e8;                  % Speed of light (m/s)
lambda = c / f;           % Wavelength (m)

h_tx_agl = 52.0;          % Transmitter height above ground (m)
h_rx_agl = 2.4;           % Receiver height above ground (m)

% Earth Geometry Parameters
R_earth = 6371e3;         % Earth radius (m)
k_factor = 4/3;           % Standard atmosphere refraction
R_eff = k_factor * R_earth; % Effective earth radius

max_dist = 10000;         % Simulation distance (m)
step_dist = 100;          % Step size for receiver position (m)

% --- Terrain Definition ---
% Gaussian hill centered at 5 km, height 100 m, width param 500 m
get_terrain_height = @(x) 100.0 * exp(-((x - 5000).^2) / (2 * 500^2));

% --- Fresnel Integral Function ---
% Calculates diffraction loss using exact Fresnel integrals
% J(v) = -20 log10 | F(v) |
% where F(v) = (1+i)/2 * integral_{v}^{inf} exp(-i*pi*t^2/2) dt
calc_diffraction_loss = @(nu) calculate_fresnel_loss(nu);

% --- Simulation ---
rx_distances = 100:step_dist:max_dist;
total_losses = zeros(size(rx_distances));
diff_losses = zeros(size(rx_distances));
fspl_losses = zeros(size(rx_distances));

% Transmitter Position (x=0)
tx_x = 0;
tx_y_terr = get_terrain_height(tx_x);
% In curved earth geometry, we often project to flat earth for plotting,
% but for calculation, we use the effective heights.
% Let's use the standard parabolic approximation for earth curvature drop
% relative to a tangent plane at the midpoint or Tx.
% A robust method is:
% h_obs = h_terrain + h_earth_bulge - h_los_chord
% h_earth_bulge(x) approx x * (d - x) / (2 * R_eff)
% where x is distance from Tx along the path, d is total path length.

for i = 1:length(rx_distances)
    d = rx_distances(i); % Total link distance

    % Receiver Position
    rx_x = d;
    rx_y_terr = get_terrain_height(rx_x);

    % 1. Free Space Path Loss (FSPL)
    % Using 3D distance assuming flat ground for the direct ray length approx is sufficient
    % or just d as d >> h.
    dist_3d = sqrt(d^2 + (rx_y_terr + h_rx_agl - (tx_y_terr + h_tx_agl))^2);
    L_fs = 20 * log10(dist_3d) + 20 * log10(f) - 147.55;
    % (Standard FSPL formula using meters and Hz: 20log(d) + 20log(f) - 147.55)

    % 2. Find Dominant Knife Edge (Max nu)
    % Check intermediate points
    num_check_points = 1000;
    x_check = linspace(0, d, num_check_points);

    % Remove Tx and Rx points to avoid singularities
    x_check = x_check(2:end-1);

    if isempty(x_check)
        L_d = 0;
    else
        % Terrain height at check points
        y_terr_check = get_terrain_height(x_check);

        % Effective Earth Curvature (Bulge)
        % The height of the earth bulge relative to the chord connecting Tx and Rx
        % h_bulge = (d1 * d2) / (2 * R_eff)
        d1_vec = x_check;       % Dist from Tx
        d2_vec = d - x_check;   % Dist from Rx
        h_bulge = (d1_vec .* d2_vec) / (2 * R_eff);

        % Total Obstacle Height relative to chord
        % We assume Tx and Rx are at their respective heights above the reference chord endpoints.
        % Actually, it's easier to define the LOS line between the effective Tx and Rx tips
        % taking into account that the "ground" curves up by h_bulge relative to chord.

        % Let's stick to the definition:
        % h = Height of obstacle TOP above the straight line connecting Tx and Rx.
        % Obstacle Top = Terrain + Earth Bulge (relative to chord)
        % Tx Height relative to chord = h_tx_agl + tx_y_terr (assuming tx_y_terr is relative to chord datum at 0? No.)
        % Let's assume the "x-axis" is the curved earth surface unwrapped (distance).
        % The chord connects (0, H_tx_abs) and (d, H_rx_abs).
        % But the terrain is defined on the curved surface.
        % Height of obstacle relative to chord = y_terr_check + h_bulge.
        % Height of Tx relative to chord = tx_y_terr + h_tx_agl.
        % (Note: curvature is zero at endpoints relative to chord if we define chord endpoints at surface,
        % but we define chord between Tx and Rx tips? No, usually earth bulge is added to terrain).

        % Correct Logic:
        % 1. Flat Earth Line: connect (0, Tx_AGL+Tx_Elev) to (d, Rx_AGL+Rx_Elev).
        % 2. Effective Obstacle Height: Terrain_Elev + Earth_Bulge.
        %    Wait, Earth Bulge is 0 at endpoints.
        %    So:
        %    H_obs(x) = y_terr_check(x) + h_bulge(x)
        %    H_line(x) = H_tx + (H_rx - H_tx) * (x / d)
        %      where H_tx = tx_y_terr + h_tx_agl
        %            H_rx = rx_y_terr + h_rx_agl
        %    Clearance h = H_obs(x) - H_line(x)

        H_tx = tx_y_terr + h_tx_agl;
        H_rx = rx_y_terr + h_rx_agl;

        H_obs_vec = y_terr_check + h_bulge;
        H_line_vec = H_tx + (H_rx - H_tx) .* (x_check ./ d);

        h_clearance_vec = H_obs_vec - H_line_vec; % Positive if blocking

        % Fresnel Parameter nu
        % nu = h * sqrt( (2/lambda) * (1/d1 + 1/d2) )
        nu_vec = h_clearance_vec .* sqrt( (2/lambda) .* ( (1./d1_vec) + (1./d2_vec) ) );

        % Find Single Dominant Obstacle
        [max_nu, max_idx] = max(nu_vec);

        % Calculate Loss
        L_d = calc_diffraction_loss(max_nu);
    end

    diff_losses(i) = L_d;
    fspl_losses(i) = L_fs;
    total_losses(i) = L_fs + L_d;
end

% --- Plotting ---
figure('Name', 'Single Knife Edge Diffraction with Earth Curvature', 'NumberTitle', 'off');

% 1. Path Loss vs Distance
subplot(2, 1, 1);
plot(rx_distances/1000, total_losses, 'b-', 'LineWidth', 2);
hold on;
plot(rx_distances/1000, fspl_losses, 'k--', 'LineWidth', 1.5);
grid on;
title(['Path Loss vs Distance (f = ' num2str(f_MHz) ' MHz)']);
xlabel('Distance (km)');
ylabel('Path Loss (dB)');
legend('Total Path Loss (FSPL + Diffraction)', 'Free Space Path Loss', 'Location', 'NorthWest');

% 2. Geometry for Max Distance
subplot(2, 1, 2);
d_plot = max_dist;
x_plot = linspace(0, d_plot, 1000);
y_terr_plot = get_terrain_height(x_plot);

% Earth bulge for plot
d1_p = x_plot;
d2_p = d_plot - x_plot;
h_bulge_p = (d1_p .* d2_p) / (2 * R_eff);

% Effective Terrain (Terrain + Bulge)
y_eff_plot = y_terr_plot + h_bulge_p;

% Tx and Rx
H_tx_plot = get_terrain_height(0) + h_tx_agl; % Bulge is 0 at 0
H_rx_plot = get_terrain_height(d_plot) + h_rx_agl; % Bulge is 0 at d

% LOS Line
y_los_plot = H_tx_plot + (H_rx_plot - H_tx_plot) .* (x_plot ./ d_plot);

% Plotting
hold on;
% Area for Effective Terrain
area(x_plot/1000, y_eff_plot, 'FaceColor', [0.7 0.7 0.7], 'EdgeColor', 'none', 'DisplayName', 'Effective Earth Profile');
% Plot original terrain for reference (dashed)
plot(x_plot/1000, y_terr_plot, 'g--', 'DisplayName', 'Original Terrain');

% LOS
plot(x_plot/1000, y_los_plot, 'r--', 'LineWidth', 1.5, 'DisplayName', 'LOS Path');

% Tx and Rx
plot(0, H_tx_plot, 'b^', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
plot(d_plot/1000, H_rx_plot, 'rv', 'MarkerSize', 8, 'MarkerFaceColor', 'r');

grid on;
title(['Link Geometry at ' num2str(d_plot/1000) ' km (Effective Earth Radius k=4/3)']);
xlabel('Distance (km)');
ylabel('Height (m)');
legend('Location', 'best');
hold off;

% --- Helper Functions ---
function L_db = calculate_fresnel_loss(v)
    % Calculates diffraction loss L(v) in dB using exact Fresnel Integrals
    % L(v) = -20 log10 | F(v) |
    % F(v) = (1+i)/2 * integral(exp(-i*pi*t^2/2), v, inf)

    if v <= -5 % Deep LOS
        L_db = 0;
        return;
    end

    % Fresnel Integrals C(x) and S(x) definition varies.
    % MATLAB's fresnelc/s are integrals from 0 to x.
    % The form required is integral from v to infinity.
    % integral_v^inf = integral_0^inf - integral_0^v
    % integral_0^inf exp(-i*pi*t^2/2) dt = (1-i)/2

    % However, to be dependency-free (toolbox wise), we use numerical integration
    fun = @(t) exp(-1i * pi * t.^2 / 2);

    % For large v, the integral oscillates heavily.
    % But for practical diffraction v is usually between -5 and 5 or 10.
    % If v is very large, loss is high.

    try
        % Calculate Complex Fresnel Integral from v to Inf
        % We use a large upper bound instead of Inf to avoid numerical issues if needed,
        % but 'integral' handles Inf well for converging integrals.
        % This integral does not converge absolutely, but the Fresnel integrals have limits.
        % Limit x->inf C(x) = 0.5, S(x) = 0.5.
        % So integral_0^inf ... = (0.5 - i*0.5) * sqrt(something)?
        % Wait, definition:
        % C(x) = int_0^x cos(pi t^2/2) dt
        % S(x) = int_0^x sin(pi t^2/2) dt
        % integral_0^inf e^{-i pi t^2/2} = (0.5 - 0.5i)

        % So integral_v^inf = (0.5 - 0.5i) - (C(v) - i S(v))
        %                   = (0.5 - C(v)) - i (0.5 - S(v))

        % We can use 'integral' to calculate C(v) and S(v)
        Cv = integral(@(t) cos(pi*t.^2/2), 0, v);
        Sv = integral(@(t) sin(pi*t.^2/2), 0, v);

        real_part = 0.5 - Cv;
        imag_part = 0.5 - Sv; % Note the minus sign in front of i in the exp expansion

        % F_v = ((1+1i)/2) * (real_part - 1i * imag_part)
        complex_F = ((1+1i)/2) * (real_part - 1i * imag_part);

        mag = abs(complex_F);
        L_db = -20 * log10(mag);

        if L_db < 0
            L_db = 0;
        end

    catch
        % Fallback if integration fails (should not happen)
        L_db = 0;
    end
end
