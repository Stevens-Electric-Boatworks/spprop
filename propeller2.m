%% SPP Analysis - Finding ideal J and P/D and D given velocity
%% STARTUP
clear; clc;

%---Warning! Read before use!---%
%Original data btwn P/D 0.8-1.2, if you extrapolate, do not always trust. 
% Valid diameter range: 0.075-0.450 m
%% --- 1. Define Physical Inputs (User Controlled) ---
rho = 1025;              % Seawater density (kg/m^3)
V_knots = 80;            % INPUT: Speed
D_meters = 0.100:0.01:0.450;        % INPUT: Diameter in meters 
PD_ratio_range=0.8:0.1:1.2;
P_provided = 70000;       % INPUT: Mechanical Power Provided (Watts)
w = 0; %Wake fraction coefficient
Pefficiency = 0.90;

%% Inputs (do not change)

D_ref = 0.25;                     % Reference model diameter (L5.67 series) in meters
results = cell(size(PD_ratio_range, 2), size(D_meters,2));
P_provided = Pefficiency*P_provided;

for i=1:size(results,1)
    for j=1:size(results,2)
        %% --- 2. Unit Conversions & Fixed Ratios ---
        Va = V_knots-w*V_knots;     
        V = Va * 0.514444;           % Speed in m/s
        D_inches = D_meters(j) / 0.0254;    
        PD_ratio = PD_ratio_range(i);
        %% --- 3. Calculate SPP Immersed Area (Ao') ---
        % Surface piercing propellers typically operate at 50% immersion (It = 0.5)
        % Therefore, the immersed area is half the disk area.
        Ao_prime = 0.5 * (pi * D_meters(j)^2) / 4; 
        
        %% --- 4. Apply SPP Scaling Factors (Seif & Teimouri, 2023) ---
        % Based on the paper, KT and KQ increase with diameter scale.
        % We use an empirical logarithmic fit matching the 24.46% (KT) and 8.14% (KQ) 
        % variance observed when scaling diameter by a factor of 2.
        Scale_Ratio = D_meters(j) / D_ref; 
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
        n_range = V ./ (j_range .* D_meters(j)); % Required Rotational Speed (RPS)
        RPM_range = n_range.*60;
        
        valid_rpm = RPM_range <= 10000;
        j_range = j_range(valid_rpm);
        n_range = n_range(valid_rpm);
        RPM_range = RPM_range(valid_rpm);
        
        if isempty(RPM_range)
            results{i,j} = zeros(1,5);
            continue;
        end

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
        P_demand = n_range.^3 .* KQ_scaled .* rho .* D_meters(j)^3 .* Ao_prime .* 2 .* pi;
        
       
        % SPP Torque Eq uses Immersed Area: Q = K'Q * rho * n^2 * D^3 * Ao'
        Torque = KQ_scaled.* rho.* n_range.^2 .* D_meters(j).^3 .* Ao_prime; 
        
        % SPP Thrust Eq uses Immersed Area: T = K'T * rho * n^2 * D^2 * Ao'
        Thrust = KT_scaled .* rho .* n_range.^2 .* D_meters(j).^2 .* Ao_prime;
        
        valid_idx = P_demand <= P_provided;
        if any(valid_idx)
            valid_indices = find(valid_idx);
            [~, local_idx] = max(Thrust(valid_idx));
            idx = valid_indices(local_idx);
        else
            [~, idx] = min(P_demand);
        end


        %% --- 6. Extracted Results at Operating Point ---
        opt_RPM = n_range(idx) * 60;
        opt_J = j_range(idx);
        
        % SPP Torque Eq uses Immersed Area: Q = K'Q * rho * n^2 * D^3 * Ao'
        opt_Torque = KQ_scaled(idx) .* rho .* n_range(idx).^2 .* D_meters(j)^3 .* Ao_prime; 
        
        % SPP Thrust Eq uses Immersed Area: T = K'T * rho * n^2 * D^2 * Ao'
        opt_Thrust = KT_scaled(idx) .* rho .* n_range(idx).^2 .* D_meters(j)^2 .* Ao_prime; 
        opt_Efficiency = (KT_scaled(idx) / KQ_scaled(idx)) * (opt_J / (2 * pi));
        
        result = [opt_RPM, opt_Torque, opt_Thrust, opt_J, opt_Efficiency];
        if all(isfinite(result))
            results{i,j} = result;
        else
            results{i,j} = zeros(1,5);
        end
    end
end


%% --- 7. Display Performance ---
maxThrust = 0;
maxThrustIndex=[0 0];
for i=1:size(results,1)
    for j=1:size(results,2)
        thrust = results{i,j}(3);
        if thrust>maxThrust
            maxThrust=thrust;
            maxThrustIndex=[i j];
        end

    end
end
resultOutput = results{maxThrustIndex(1), maxThrustIndex(2)};

fprintf('--- EQUILIBRIUM SOLVED (%.0fW Input) ---\n', P_provided);
fprintf('These values are valid for 50 Percent immersion \n');
fprintf('P/D ratio:          %.4f \n ',  PD_ratio_range(maxThrustIndex(1)));
fprintf('Diameter:           %.4f m\n', D_meters(maxThrustIndex(2)));
fprintf('Solved RPM:         %.0f RPM\n', resultOutput(1));
fprintf('Required Torque:    %.2f Nm\n', resultOutput(2));
fprintf('Resulting Thrust:   %.2f N\n', resultOutput(3));
fprintf('Operating J:        %.4f\n', resultOutput(4));
fprintf('Efficiency (eta):   %.2f%%\n', resultOutput(5) * 100);

resultMatrix = vertcat(results{:});
[PD_grid, D_grid] = ndgrid(PD_ratio_range, D_meters);

resultsTable = table( ...
    PD_grid(:), D_grid(:), resultMatrix(:,1), resultMatrix(:,2), ...
    resultMatrix(:,3), resultMatrix(:,4), resultMatrix(:,5), ...
    'VariableNames', {'PD_Ratio','Diameter_m','RPM','Torque_Nm', ...
                      'Thrust_N','Advance_Coefficient','Efficiency'});

writetable(resultsTable, 'propeller_results.xlsx');