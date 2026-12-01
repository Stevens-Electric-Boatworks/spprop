%% SPP Analysis - Analyzing given propeller thrust at all speeds

%% STARTUP
clear; clc;

%---Warning! Read before use!---%
%Original data btwn P/D 0.8-1.2, if you extrapolate, do not always trust. 
% D 0.1:0.5
%% --- 1. Define Physical Inputs (User Controlled) ---
rho = 1025;              % Seawater density (kg/m^3)
V_knots_range = 10:1:80;            % INPUT: Speed
D_meters = 0.23;        % INPUT: Diameter in meters 
PD_ratio=0.8;
P_provided = 70000;       % INPUT: Mechanical Power Provided (Watts)
w = 0; %Wake fraction coefficient
Pefficiency = 0.90;

%% Inputs (do not change)

D_ref = 0.25;                     % Reference model diameter (L5.67 series) in meters
results = cell(size(V_knots_range, 2), 1);
P_provided = Pefficiency*P_provided;

for i=1:size(results,1)
    %% --- 2. Unit Conversions & Fixed Ratios ---
    Va = V_knots_range(i)-w*V_knots_range(i);     
    V = Va * 0.514444;           % Speed in m/s
    D_inches = D_meters / 0.0254;    
    %% --- 3. Calculate SPP Immersed Area (Ao') ---
    % Surface piercing propellers typically operate at 50% immersion (It = 0.5)
    % Therefore, the immersed area is half the disk area.
    Ao_prime = 0.5 * (pi * D_meters^2) / 4; 
    
    %% --- 4. Apply SPP Scaling Factors (Seif & Teimouri, 2023) ---
    % Based on the paper, KT and KQ increase with diameter scale.
    % We use an empirical logarithmic fit matching the 24.46% (KT) and 8.14% (KQ) 
    % variance observed when scaling diameter by a factor of 2.
    Scale_Ratio = D_meters / D_ref; 
    KT_Scale_Multiplier = 1 + 0.35 * log10(Scale_Ratio);
    KQ_Scale_Multiplier = 1 + 0.12 * log10(Scale_Ratio);
    
    %fprintf('--- SPP SCALING APPLIED ---\n'); %scaling! important. 
   % fprintf('Scale Ratio vs Base Model: %.2f\n', Scale_Ratio);
   % fprintf('KT Scale Multiplier:       %.2f\n', KT_Scale_Multiplier);
   % fprintf('KQ Scale Multiplier:       %.2f\n\n', KQ_Scale_Multiplier);
    
    %% --- 5. Solving for Operating Equilibrium ---
    % We search for the Advance Coefficient (J) where Torque demand matches P_provided.
    % NOTE: For SPPs, Wake Fraction (wt) is assumed 0, so J_A = J_T
    j_range = 0.5 : 0.001 : 1.6;
    n_range = V ./ (j_range .* D_meters); % Required Rotational Speed (RPS)
    
    
    %Performance of a family of surface piercing propellers - Revisions made
    %(refer in following as "literature")
    %accordingly
    
    
    %the following coefficients are for 5 bladed propellers, corresdponds to
    %eqns 8 and 9 in literature. Quadratic regression used, good for working at
    %larger attack angles
    % Surface Piercing Thrust Coefficient (K'T) - Eq 8 (Quadratic)
    % KT_base = -0.61986 .* j_range ...
    %           + 0.14553 .* PD_ratio ...
    %           + 0.72956 .* j_range .* PD_ratio ...
    %           - 0.30490 .* j_range.^2 ...
    %           - 0.12523 .* PD_ratio.^2 ...
    %           + 0.28459;
    
    % Surface Piercing Torque Coefficient (10K'Q) - Eq 9 (Quadratic)
    % num_KQ_base = -0.18468 .* j_range ...
    %               - 1.20569 .* PD_ratio ...
    %               + 0.69548 .* j_range .* PD_ratio ...
    %               - 0.56171 .* j_range.^2 ...
    %               + 0.80543 .* PD_ratio.^2 ...
    %               + 0.75101;
    % KQ_base = num_KQ_base ./ 10;
    
    
    %---Here will report other sets of coeffs, use when necessary---%
    
    % %linear regression for five blades, use at small, steady angles.
    % %Corresponds to eqns 6 and 7 in literature.
    % 
    % KT_base = -0.51362 .* j_range ...
    %           + 0.63809 .* PD_ratio ...
    %           - 0.01018;
    % 
    % % Surface Piercing Torque Coefficient (10K'Q) - Eq 9 (Quadratic)
    % num_KQ_base = -0.64987 .* j_range ...
    %               + 1.11662 .* PD_ratio ...
    %               - 0.15068;
    % KQ_base = num_KQ_base ./ 10;
    
    % %quadratic regression for four blades. May use for reference to see
    % %difference esp. when you actual blade has different numbers.
    % %Please note thrust coefficients are not that different from 5 blades. 
    KT_base = -0.691625 .* j_range ...
              + 0.794973 .* PD_ratio ...
              + 0.870696 .* j_range .* PD_ratio ...
              - 0.395012 .* j_range.^2 ...
              - 0.515183 .* PD_ratio.^2;

    % % Surface Piercing Torque Coefficient (10K'Q) - Eq 9 (Quadratic)
    num_KQ_base = -0.300453 .* j_range ...
                  + 0.543738 .* PD_ratio ...
                  + 0.877638 .* j_range .* PD_ratio ...
                  - 0.649314 .* j_range.^2 ...
                  - 0.208974 .* PD_ratio.^2;

    KQ_base = num_KQ_base ./ 10;
    
    % Apply Scale Multipliers
    KT_scaled = KT_base .* KT_Scale_Multiplier;
    KQ_scaled = KQ_base .* KQ_Scale_Multiplier;
    
    % Power Demand Eq: P = n * Q * 2pi 
    % SPP Torque Eq uses Immersed Area: Q = K'Q * rho * n^2 * D^3 * Ao'
    P_demand = n_range.^3 .* KQ_scaled .* rho .* D_meters^3 .* Ao_prime .* 2 .* pi;
    
   
    % SPP Torque Eq uses Immersed Area: Q = K'Q * rho * n^2 * D^3 * Ao'
    Torque = KQ_scaled.* rho.* n_range.^2 .* D_meters.^3 .* Ao_prime; 
    
    % SPP Thrust Eq uses Immersed Area: T = K'T * rho * n^2 * D^2 * Ao'
    Thrust = KT_scaled .* rho .* n_range.^2 .* D_meters.^2 .* Ao_prime;
    
    [~, idx] = max(Thrust);



    %% --- 6. Extracted Results at Operating Point ---
    opt_RPM = n_range(idx) * 60;
    opt_J = j_range(idx);
    
    % SPP Torque Eq uses Immersed Area: Q = K'Q * rho * n^2 * D^3 * Ao'
    opt_Torque = KQ_scaled(idx) * rho * n_range(idx)^2 * D_meters^3 * Ao_prime; 
    
    % SPP Thrust Eq uses Immersed Area: T = K'T * rho * n^2 * D^2 * Ao'
    opt_Thrust = KT_scaled(idx) * rho * n_range(idx)^2 * D_meters^2 * Ao_prime; 
    opt_Efficiency = (KT_scaled(idx) / KQ_scaled(idx)) * (opt_J / (2 * pi));
    
    results{i,1} = [V,opt_RPM, opt_Torque, opt_Thrust, opt_J, opt_Efficiency]; %speed is saved in m/s

end


%% --- 7. Display Performance ---
 
data = vertcat(results{:});
Velocity = data(:,1);
Thrust = data(:,4);

figure;
plot(Velocity, Thrust, 'LineWidth', 1.5);
xlabel('Velocity (m/s)');
ylabel('Thrust (N)');
title('Thrust vs. Velocity');
grid on;
