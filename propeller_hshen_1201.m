%% SPP Analysis - Operating point with power and RPM limits, scale effects
% propeller_hshen_1201.m  (H. Shen, 2026-12-01; updated from prop_1119_henry.m)
% vert_hshen_1201.m runs this file and uses its results table.
%
% Changes from prop_1119_henry.m, taking in the team upload propeller2.m / propeller3.m:
%  - Speed sweep: V_knots may be a list -> thrust-vs-speed curve (as in propeller3.m),
%    with every point held to the delivered power. propeller3.m took the largest
%    thrust over J with no power check, so every point sat at J = 0.5 (~2.5 MW at 80 kn).
%  - Maximum shaft speed maxRPM (10000 as in propeller2.m): when the power balance
%    needs more RPM, the propeller runs at maxRPM and absorbs less than full power.
%  - Scale effects stay on the [S] table (seifScaleMultiplier). The log10 fit in the
%    upload gives +10.5% (KT) / +3.6% (KQ) per doubling of D, not the 24.46% / 8.14%
%    it quotes.
%  - The results table adds speed, shaft angle, absorbed power and the limiting factor.
%
% Sources
%  [F] Ferrando, Crotti, Viviani - "Performance of a family of surface piercing
%      propellers" (Univ. Genoa). Regressions Eq. 6-11.
%      K'T = T/(rho n^2 D^2 A0'),  K'Q = Q/(rho n^2 D^3 A0')          (Eq. 5)
%      J_psi = V_A cos(psi)/(n D)                                      (Eq. 4)
%      Regressions are valid ONLY above the critical J (partially ventilated).
%  [S] Seif & Teimouri - "The study on the scaling effects in the surface
%      piercing propeller", Ocean Engineering 267 (2023). CFD of a 5-blade SPP
%      (P/D 1.342) at D = 75/150/300/450 mm, J = 0.6-1.2, Fn = 0.66 and 4.
clear; clc;

%---Warning! Read before use!---%
% Regression data: L5.67 (5 blades) P/D 0.8-1.2, L4.68 (4 blades) P/D 0.8-1.4.
% Below the critical J the propeller is fully ventilated and the regressions do not apply.
% [F] tank tests ran at Fn ~2 and [S] up to Fn = 4; higher Froude numbers are extrapolation.
% Scale data [S] covers D = 0.075-0.45 m and J = 0.6-1.2 (held flat outside that range).

%---CAVEATS: values read manually from figures (approximate)---%
% (1) Scale table in seifScaleMultiplier(): read by eye from [S] Fig. 9 bar chart,
%     EXCEPT 24.46% (KT, 150->300 mm, J=1.2) and 8.14% (KQ, 150->300 mm, J=0.6),
%     which are exact values quoted in the [S] conclusions. Expect +/- ~2% points.
% (2) Critical J estimate (Jcr_est): read by eye from [F] Fig. 25 (5 blades only,
%     Fn ~2, P/D 0.8/1.0/1.2 -> Jcr ~0.6/0.8/1.0). Used as a rough guide for 4 blades
%     too, and extrapolated outside P/D 0.8-1.2. For P/D 1.342, [S] reports Jcr
%     0.6-0.7 (Fn 0.66) and 0.8-0.9 (Fn 4), lower than this extrapolation gives.
% (3) [S] scale data is for ONE 5-blade propeller (P/D 1.342, It = 0.7, Fn = 0.66);
%     applying it to other P/D, blade numbers or Fn is an assumption.
% (4) D_ref = 0.25 m is exact for L5.67 (5 blades); for L4.68 (4 blades) it is assumed.

%% --- 1. Inputs (user controlled) ---
rho            = 1025;          % Seawater density (kg/m^3)
V_knots        = 10:5:80;       % Boat speed(s) (knots). One value -> design sweep at that
                                % speed; several values -> thrust-vs-speed curve
D_meters       = 0.23;          % Diameter(s) (m), e.g. 0.10:0.01:0.45 for a sweep
PD_ratio_range = 0.8;           % P/D value(s), e.g. 0.8:0.1:1.2 for a sweep
P_input        = 70000;         % Mechanical power provided (W)
Pefficiency    = 0.90;          % Transmission efficiency (shaft power / input)
maxRPM         = 10000;         % Max propeller shaft speed (RPM). 10000 as in the team
                                % upload; set to the motor/gearbox limit
w              = 0;             % Wake fraction (SPP: normally 0)
psi_deg        = 6;             % Shaft inclination (deg). [F] tested 4, 6, 8 deg
series         = 'L4.68_quad';  % 'L4.68_quad' (4 blades, Eq. 10-11)
                                % 'L5.67_quad' (5 blades, Eq. 8-9, larger attack angles)
                                % 'L5.67_lin'  (5 blades, Eq. 6-7, small steady angles)
maxFigures     = 6;             % Max number of figures to open
outFile        = 'propeller_results.xlsx';

%% --- 2. Fixed values (do not change) ---
D_ref      = 0.25;              % [F] model diameter (L5.67). L4.68 diameter is not given
                                % in [F]; 0.25 m is assumed for it as well.
j_range    = 0.5 : 0.001 : 2.5; % Search range for J_psi
P_provided = Pefficiency * P_input;
if any(V_knots <= 0)
    error('Speeds in V_knots must be above zero.');
end

switch series
    case 'L5.67_quad'   % [F] Eq. 8 (K'T) and Eq. 9 (10K'Q)
        KT_fun   = @(J,PD) -0.61986*J + 0.14553*PD + 0.72956*J.*PD ...
                           - 0.30490*J.^2 - 0.12523*PD.^2 + 0.28459;
        KQ10_fun = @(J,PD) -0.18468*J - 1.20569*PD + 0.69548*J.*PD ...
                           - 0.56171*J.^2 + 0.80543*PD.^2 + 0.75101;
        PD_valid = [0.8 1.2];
    case 'L5.67_lin'    % [F] Eq. 6 (K'T) and Eq. 7 (10K'Q)
        KT_fun   = @(J,PD) -0.51362*J + 0.63809*PD - 0.01018;
        KQ10_fun = @(J,PD) -0.64987*J + 1.11662*PD - 0.15068;
        PD_valid = [0.8 1.2];
    case 'L4.68_quad'   % [F] Eq. 10 (K'T) and Eq. 11 (10K'Q)
        KT_fun   = @(J,PD) -0.691625*J + 0.794973*PD + 0.870696*J.*PD ...
                           - 0.395012*J.^2 - 0.515183*PD.^2;
        KQ10_fun = @(J,PD) -0.300453*J + 0.543738*PD + 0.877638*J.*PD ...
                           - 0.649314*J.^2 - 0.208974*PD.^2;
        PD_valid = [0.8 1.4];
    otherwise
        error('Unknown series "%s".', series);
end

%% --- 3. Sweep over speed x P/D x diameter ---
nV  = numel(V_knots);
nPD = numel(PD_ratio_range);
nD  = numel(D_meters);
[V_grid, PD_grid, D_grid] = ndgrid(V_knots, PD_ratio_range, D_meters);
N = numel(V_grid);
speedSweep = nV > 1;

RPM    = nan(N,1);  Torque = nan(N,1);  Thrust = nan(N,1);  J_op = nan(N,1);
Eta    = nan(N,1);  P_abs  = nan(N,1);  Valid  = false(N,1);
LimitedBy = repmat({''}, N, 1);
Notes     = repmat({''}, N, 1);
figCount  = 0;
btState   = warning('query', 'backtrace');   % one line per warning, no stack trace
warning('off', 'backtrace');

for k = 1:N
    Vk = V_grid(k);  PD = PD_grid(k);  D = D_grid(k);
    tag = sprintf('V=%.1f kn, P/D=%.2f, D=%.3f m', Vk, PD, D);

    Va = Vk * (1 - w) * 0.514444;                 % Advance speed (m/s)

    % Immersed area at 50% immersion (It = 0.5): half the disc area
    Ao_prime = 0.5 * (pi * D^2) / 4;

    % Rotational speed for each J_psi ([F] Eq. 4)
    n_range = Va * cosd(psi_deg) ./ (j_range .* D);   % rps

    % Coefficients from the selected regression, with scale correction from [S]
    [mKT, mKQ] = seifScaleMultiplier(D, D_ref, j_range);
    KT_scaled = KT_fun(j_range, PD) .* mKT;
    KQ_scaled = KQ10_fun(j_range, PD) / 10 .* mKQ;

    % Power demand: P = 2*pi*n*Q,  Q = K'Q * rho * n^2 * D^3 * A0'
    P_demand = 2*pi * rho .* KQ_scaled .* n_range.^3 .* D^3 .* Ao_prime;

    % Operating point (a): the propeller absorbs the full delivered power
    [~, idx] = min(abs(P_demand - P_provided));
    limit   = 'power';
    edgeHit = idx == 1 || idx == numel(j_range);

    J_here  = j_range(idx);

    % Operating point (b): that needs more than maxRPM -> run at maxRPM, below full power
    if n_range(idx) * 60 > maxRPM
        J_here  = Va * cosd(psi_deg) / (maxRPM / 60 * D);   % exact J at maxRPM
        limit   = 'RPM';
        edgeHit = J_here < j_range(1) || J_here > j_range(end);
    end

    % Coefficients and loads at the operating J
    [mKT1, mKQ1] = seifScaleMultiplier(D, D_ref, J_here);
    KT_op = KT_fun(J_here, PD) * mKT1;
    KQ_op = KQ10_fun(J_here, PD) / 10 * mKQ1;
    n_op  = Va * cosd(psi_deg) / (J_here * D);

    RPM(k)       = n_op * 60;
    J_op(k)      = J_here;
    Torque(k)    = KQ_op * rho * n_op^2 * D^3 * Ao_prime;
    Thrust(k)    = KT_op * rho * n_op^2 * D^2 * Ao_prime;   % along shaft
    P_abs(k)     = 2*pi * n_op * Torque(k);
    Eta(k)       = (KT_op / KQ_op) * (J_op(k) / (2*pi));
    LimitedBy{k} = limit;

    % --- Validity checks ---
    % CAVEAT (2): Jcr points read manually from [F] Fig. 25 (approximate, 5 blades, Fn ~2)
    Jcr_est = interp1([0.8 1.0 1.2], [0.6 0.8 1.0], PD, 'linear', 'extrap');
    Fn = Va / sqrt(9.81 * D);
    problems = {};   % make the result invalid
    cautions = {};   % result usable but extrapolated or limited
    if edgeHit
        if strcmp(limit, 'power')
            problems{end+1} = 'power never matched inside J range (result is the range edge)';
        else
            problems{end+1} = sprintf('J at %.0f RPM lies outside the J range', maxRPM);
        end
    end
    if KT_op <= 0
        if strcmp(limit, 'power')
            problems{end+1} = 'negative thrust at operating point (not enough power for this speed)';
        else
            problems{end+1} = sprintf('negative thrust at operating point (%.0f RPM too low for this speed)', maxRPM);
        end
    end
    if J_op(k) < Jcr_est
        problems{end+1} = sprintf('J=%.2f below critical J~%.2f (fully ventilated, regression not valid)', ...
                                  J_op(k), Jcr_est);
    end
    if strcmp(limit, 'RPM')
        cautions{end+1} = sprintf('RPM-limited: absorbs %.0f of %.0f W', P_abs(k), P_provided);
    end
    if PD < PD_valid(1) || PD > PD_valid(2)
        cautions{end+1} = sprintf('P/D outside %.1f-%.1f data range', PD_valid(1), PD_valid(2));
    end
    if Fn > 4
        cautions{end+1} = sprintf('Fn=%.1f beyond tested data (<=4)', Fn);
    end
    if D < 0.075 || D > 0.45
        cautions{end+1} = 'D outside 0.075-0.45 m scale data (scale factor held at limit)';
    end

    Valid(k) = isempty(problems);
    Notes{k} = strjoin([problems, cautions], '; ');
    for m = 1:numel(problems), warning('%s: %s', tag, problems{m}); end
    for m = 1:numel(cautions), fprintf('Note (%s): %s\n', tag, cautions{m}); end

    % --- Power-vs-J plot (single speed only; limited number of windows) ---
    if ~speedSweep && figCount < maxFigures
        figCount = figCount + 1;
        figure;
        plot(j_range, P_demand, 'b-', 'LineWidth', 1.5); hold on;
        yline(P_provided, 'r--', 'LineWidth', 1.5);
        xline(Jcr_est, 'k:', 'J_{cr} (est.)');
        xline(Va * cosd(psi_deg) / (maxRPM / 60 * D), 'm-.', sprintf('%.0f RPM', maxRPM));
        plot(J_op(k), P_abs(k), 'ko', 'MarkerFaceColor', 'k');
        grid on;
        xlabel('Advance Coefficient, J_\psi');
        ylabel('Power Demand (W)');
        title(sprintf('Power Demand vs J: V = %.1f kn, P/D = %.3f, D = %.3f m', Vk, PD, D));
        legend('Power demand', 'Delivered power', 'Critical J (est.)', 'Max RPM', ...
               'Operating point', 'Location', 'best');
        hold off;
    end
end
warning(btState);

%% --- 4. Thrust-vs-speed plots (speed sweep) ---
if speedSweep
    for i = 1:nPD
        for j = 1:nD
            if figCount >= maxFigures, break; end
            figCount = figCount + 1;
            kk = (1:nV)' + (i-1)*nV + (j-1)*nV*nPD;     % rows of this propeller
            ok = Valid(kk);
            figure;
            subplot(2,1,1);
            plot(V_knots, Thrust(kk), 'b-'); hold on;
            plot(V_knots(ok), Thrust(kk(ok)), 'bo', 'MarkerFaceColor', 'b');
            plot(V_knots(~ok), Thrust(kk(~ok)), 'rx', 'MarkerSize', 8);
            yline(0, 'k-');
            grid on; hold off;
            ylabel('Thrust along shaft (N)');
            title(sprintf('P/D = %.2f, D = %.3f m, %.0f W delivered, max %.0f RPM', ...
                          PD_ratio_range(i), D_meters(j), P_provided, maxRPM));
            legend('Thrust', 'Valid', 'Not valid', 'Location', 'best');
            subplot(2,1,2);
            plot(V_knots, RPM(kk), 'k-o'); hold on;
            yline(maxRPM, 'm-.', 'Max RPM');
            grid on; hold off;
            xlabel('Boat speed (knots)');
            ylabel('Propeller RPM');
        end
    end
end

%% --- 5. Display ---
fprintf('\n--- OPERATING POINTS (%.0f W delivered = %.0f%% of %.0f W input, max %.0f RPM) ---\n', ...
        P_provided, Pefficiency*100, P_input, maxRPM);
fprintf('Series %s, 50%% immersion, shaft angle %.1f deg\n', series, psi_deg);
showRows = 1:N;
if N > 40
    showRows = find(Valid)';
    fprintf('(%d cases; showing the %d valid ones - all are in %s)\n', N, numel(showRows), outFile);
end
fprintf('%7s %5s %6s %7s %9s %9s %6s %6s %8s %6s %s\n', 'V kn', 'P/D', 'D m', 'RPM', ...
        'Torque Nm', 'Thrust N', 'J', 'Eta %', 'Power W', 'Limit', 'Status');
for k = showRows
    if Valid(k), st = 'valid'; else, st = 'NOT VALID'; end
    fprintf('%7.1f %5.2f %6.3f %7.0f %9.2f %9.1f %6.3f %6.1f %8.0f %6s %s\n', ...
            V_grid(k), PD_grid(k), D_grid(k), RPM(k), Torque(k), Thrust(k), ...
            J_op(k), Eta(k)*100, P_abs(k), LimitedBy{k}, st);
end

if ~speedSweep
    % Best case at the single speed: highest thrust among valid cases
    pickThrust = Thrust;
    pickThrust(~Valid) = -Inf;
    if ~any(Valid)
        warning('No valid operating point in the sweep - showing the highest-thrust case anyway.');
        pickThrust = Thrust;
    end
    [~, kB] = max(pickThrust);
    fprintf('\n--- BEST CASE AT %.1f kn ---\n', V_grid(kB));
    fprintf('P/D ratio:          %.4f\n', PD_grid(kB));
    fprintf('Diameter:           %.4f m\n', D_grid(kB));
    fprintf('Solved RPM:         %.0f RPM (%s-limited)\n', RPM(kB), LimitedBy{kB});
    fprintf('Required Torque:    %.2f Nm\n', Torque(kB));
    fprintf('Resulting Thrust:   %.2f N (along shaft)\n', Thrust(kB));
    fprintf('Operating J_psi:    %.4f\n', J_op(kB));
    fprintf('Efficiency (eta):   %.2f%%\n', Eta(kB) * 100);
    if Valid(kB)
        fprintf('Status:             valid\n');
    else
        fprintf('Status:             NOT VALID\n');
    end
    if ~isempty(Notes{kB})
        fprintf('Notes:              %s\n', Notes{kB});
    end
end
fprintf(['Caveat: scale factors and critical J are partly read manually from paper\n' ...
         '        figures (approximate) - see CAVEATS at the top of this file.\n']);

%% --- 6. Export (read by vert_hshen_1201.m) ---
resultsTable = table(V_grid(:), PD_grid(:), D_grid(:), RPM, Torque, Thrust, J_op, Eta, ...
                     P_abs, repmat(psi_deg, N, 1), LimitedBy, Valid, Notes, ...
    'VariableNames', {'Speed_kn','PD_Ratio','Diameter_m','RPM','Torque_Nm','Thrust_N', ...
                      'Advance_Coefficient','Efficiency','Power_W','Shaft_angle_deg', ...
                      'Limited_by','Valid','Notes'});
writetable(resultsTable, outFile);

%% --- Local function ---
function [mKT, mKQ] = seifScaleMultiplier(D, D_ref, J)
% Scale multipliers for K'T and K'Q from [S] Fig. 9 (Fn = 0.66).
% CAVEAT (1): all percentages below were READ MANUALLY from the bar chart
% (approximate), EXCEPT the two marked "exact", which are quoted in the [S] text.
% Returns f(D,J)/f(D_ref,J), so the regression (made at D_ref) is rescaled to D.
D_tab = [0.075 0.15 0.30 0.45];
J_tab = [0.6 0.8 1.0 1.2];
%       J=0.6  J=0.8 J=1.0 J=1.2
dKT = [0.08   0.16  0.24  0.47;      % 75  -> 150 mm  (read manually)
       0.10   0.08  0.12  0.2446;    % 150 -> 300 mm  (read manually, except 0.2446 = exact)
       0.00   0.02  0.03  0.0554];   % 300 -> 450 mm  (0.0554 = exact max from [S] text; rest read manually)
dKQ = [0.03   0.08  0.09  0.06;      % 75  -> 150 mm  (read manually)
       0.0814 0.04  0.055 0.075;     % 150 -> 300 mm  (read manually, except 0.0814 = exact)
      -0.01   0.00  0.013 0.005];    % 300 -> 450 mm  (0.013 = exact max from [S] text, its J read
                                     %                 from chart; rest read manually)
fKT = cumprod([ones(1,4); 1 + dKT], 1);   % rows = D_tab, cols = J_tab
fKQ = cumprod([ones(1,4); 1 + dKQ], 1);

Jq = min(max(J, J_tab(1)), J_tab(end));            % hold flat outside 0.6-1.2
Dq = min(max(D, D_tab(1)), D_tab(end));
Dr = min(max(D_ref, D_tab(1)), D_tab(end));
mKT = interp2(J_tab, D_tab, fKT, Jq, Dq*ones(size(Jq))) ./ ...
      interp2(J_tab, D_tab, fKT, Jq, Dr*ones(size(Jq)));
mKQ = interp2(J_tab, D_tab, fKQ, Jq, Dq*ones(size(Jq))) ./ ...
      interp2(J_tab, D_tab, fKQ, Jq, Dr*ones(size(Jq)));
end
