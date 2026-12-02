%% SPP Analysis - Finding ideal J and P/D and D given velocity
% propeller2_aberard_1201.m (A. Berard). 2026-12-01: scale factor changed from the
% log10 fit to the Seif & Teimouri (2023) table, as in propeller_hshen_1201.m.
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
        
        %% --- 4. SPP Scaling Factors (Seif & Teimouri, 2023) ---
        % KT and KQ multipliers come from the table in seifScaleMultiplier() at the end
        % of this file (same as propeller_hshen_1201.m). They depend on diameter AND J,
        % relative to the D_ref model, so they are computed below once the J range is set.
        % (The earlier log10 fit gave only +10.5% KT / +3.6% KQ per doubling of D; the
        % 24.46% / 8.14% in the paper are 150->300 mm values at one J each, not at every J.)
        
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
        
        % Scale multipliers for this diameter at each J (Seif & Teimouri table)
        [KT_Scale_Multiplier, KQ_Scale_Multiplier] = seifScaleMultiplier(D_meters(j), D_ref, j_range);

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

%% --- Local function ---
function [mKT, mKQ] = seifScaleMultiplier(D, D_ref, J)
% Scale multipliers for K'T and K'Q from Seif & Teimouri (2023), Ocean Engineering 267,
% Fig. 9 (CFD of one 5-blade SPP, P/D 1.342, D = 75/150/300/450 mm, Fn = 0.66).
% Same table as propeller_hshen_1201.m. Values were READ BY EYE from the bar chart
% (approximate, +/- ~2% points), EXCEPT 24.46% (KT, 150->300 mm, J = 1.2) and
% 8.14% (KQ, 150->300 mm, J = 0.6), which are exact values quoted in the paper.
% Returns f(D,J)/f(D_ref,J), so the regression (made at D_ref) is rescaled to D.
% Outside D = 0.075-0.45 m and J = 0.6-1.2 the factors are held at the edge value.
D_tab = [0.075 0.15 0.30 0.45];
J_tab = [0.6 0.8 1.0 1.2];
%       J=0.6  J=0.8 J=1.0 J=1.2
dKT = [0.08   0.16  0.24  0.47;      % 75  -> 150 mm  (read manually)
       0.10   0.08  0.12  0.2446;    % 150 -> 300 mm  (read manually, except 0.2446 = exact)
       0.00   0.02  0.03  0.0554];   % 300 -> 450 mm  (0.0554 = exact max from text; rest read manually)
dKQ = [0.03   0.08  0.09  0.06;      % 75  -> 150 mm  (read manually)
       0.0814 0.04  0.055 0.075;     % 150 -> 300 mm  (read manually, except 0.0814 = exact)
      -0.01   0.00  0.013 0.005];    % 300 -> 450 mm  (0.013 = exact max from text; rest read manually)
fKT = cumprod([ones(1,4); 1 + dKT], 1);   % rows = D_tab, cols = J_tab
fKQ = cumprod([ones(1,4); 1 + dKQ], 1);

Jq = min(max(J, J_tab(1)), J_tab(end));
Dq = min(max(D, D_tab(1)), D_tab(end));
Dr = min(max(D_ref, D_tab(1)), D_tab(end));
mKT = interp2(J_tab, D_tab, fKT, Jq, Dq*ones(size(Jq))) ./ ...
      interp2(J_tab, D_tab, fKT, Jq, Dr*ones(size(Jq)));
mKQ = interp2(J_tab, D_tab, fKQ, Jq, Dq*ones(size(Jq))) ./ ...
      interp2(J_tab, D_tab, fKQ, Jq, Dr*ones(size(Jq)));
end
