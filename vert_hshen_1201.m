%% SPP Side & Vertical Forces - Parametric Estimate
% vert_hshen_1201.m  (H. Shen, 2026-12-01; updated from propVert_1119_henry.m)
% Companion to propeller_hshen_1201.m. With inputSource = 'propeller' (default) this
% file RUNS propeller_hshen_1201.m first and takes its operating points (thrust,
% torque, J, speed, shaft angle), so keep both files in the same folder. It then
% estimates the MEAN forces perpendicular to the shaft (side and vertical).
% Sources
%  [D] Dyson, P.K. (2000) - "Modelling, testing and design of a surface piercing
%      propeller drive", PhD thesis, Univ. of Plymouth, doi:10.24382/3547.
%      Sec. 3.6.3 / Fig. 38: blade load peaks just after water entry and decays
%      towards exit (after Allison 1978) -> this asymmetry gives the vertical force.
%      With uniform load the mean vertical force is ~0 (Dyson's own finding).
%      Fig. 37 / Table 3: side & vertical force ratios measured by Rose et al.
%  [R] Rose, Kruppa & Koushan (1993), FAST'93 - measurements, as reproduced in [D].
%  The model form below (arc-averaged blade forces) is OUR OWN construction from
%  [D]; it is not a published formula. Its two constants are fitted to [R].
%
% Model
%  The torque reaction acts tangentially on the immersed blades. Averaged over
%  the wet arc (half-angle a), with a load falling linearly from entry to exit:
%    F_side = c * (sin(a)/a)                     * Q / r_e   (horizontal)
%    F_vert = c * beta * (sin(a) - a*cos(a))/a^2 * Q / r_e   (upward, perpendicular to shaft)
%    r_e = max(0.7, 1 - It) * R,   a = acos((1 - 2*It) * R / r_e)
%  c    : size correction (the simple arc model over-predicts both forces)
%  beta : entry/exit load asymmetry (beta = 0 -> uniform load -> no vertical force)
%  Side force points to the side where blades ENTER the water
%  (starboard for a right-handed propeller seen from astern) [D].
clear; clc;

%---Warning! Read before use!---%
% c and beta are fitted to ONE measured propeller [R]: 4 blades, P/D 1.6,
% immersion 0.47, shaft angle 8 deg. Other propellers are matched at equal J/(P/D).
% Valid for immersion about 0.3-0.6 (no entry peak when fully submerged).
% These are MEAN forces; peak-to-peak fluctuations are typically ~50% of the mean,
% frequently more [D] - use transient loads for shaft/bearing fatigue design.

%---CAVEATS: values read manually from figures (approximate)---%
% (1) The Rose et al. points in forceCalibration() (side/thrust, vertical/thrust,
%     efficiency vs J) were READ BY EYE from [D] Fig. 37, EXCEPT the ranges quoted
%     in [D] Table 3 (exact): side/thrust 0.2-0.5 (0.45 at max eff.), vertical/thrust
%     0.2-0.4 (0.33 at max eff.).
% (2) beta from [R] near max efficiency (1.1-1.35) agrees with beta = 1.22 from
%     Dyson's own blade-load model ([D] Table 3 exact values 0.59 / 0.76 at 50%).
%     'maxEff' calibration uses c = 0.63, beta = 1.2 on that basis.
% (3) [R] data includes an 8 deg shaft angle, which itself adds vertical force,
%     so beta lumps the entry-peak effect and the shaft-angle effect together.
% (4) beta > 1 makes the linear load profile slightly negative at exit; treat
%     beta as an effective fitted constant, not a literal load shape.
% (5) Transfer to other P/D via J/(P/D) is an assumption (one P/D tested).

%% --- 1. Inputs (user controlled) ---
inputSource     = 'propeller';               % 'propeller': run propeller_hshen_1201.m, use its results
                                             % 'file'     : read a results table it wrote earlier
                                             % 'manual'   : the single operating point below
propellerScript = 'propeller_hshen_1201';    % main analysis script (same folder as this file)
resultsFile     = 'propeller_results.xlsx';  % read when inputSource = 'file'
psi_deg         = 6;                         % Shaft inclination (deg) for 'manual'; 'propeller'
                                             % and 'file' take it from the results table
It              = 0.5;                       % Immersion ratio h/D (propeller file assumes 0.5)
calibration     = 'table';                   % 'table'  : c, beta vary with J/(P/D) per [R]
                                             % 'maxEff' : fixed c = 0.63, beta = 1.2
includeInvalid  = false;                     % true: also estimate forces at operating points
                                             % the propeller file marked NOT VALID
outFile         = 'propeller_forces.xlsx';

% Manual operating point (used when inputSource = 'manual'; example from the propeller file)
V_man  = NaN;       % Boat speed (knots), display only
D_man  = 0.20;      % Diameter (m)
PD_man = 1.2;       % Pitch ratio
J_man  = 1.043;     % Advance coefficient at operating point
T_man  = 1393.86;   % Thrust along shaft (N)
Q_man  = 81.77;     % Torque (Nm)

%% --- 2. Load operating points ---
switch inputSource
    case {'propeller', 'file'}
        if strcmp(inputSource, 'propeller')
            R = runPropellerScript(propellerScript);
        else
            R = readtable(resultsFile);
        end
        D  = R.Diameter_m;  PD = R.PD_Ratio;  J = R.Advance_Coefficient;
        T  = R.Thrust_N;    Q  = R.Torque_Nm;
        V  = tableColumn(R, 'Speed_kn', NaN);              % older tables have no speed
        psi = tableColumn(R, 'Shaft_angle_deg', psi_deg);  % older tables: use psi_deg above
        ok = toLogical(tableColumn(R, 'Valid', true));
    case 'manual'
        V = V_man;  D = D_man;  PD = PD_man;  J = J_man;  T = T_man;  Q = Q_man;
        psi = psi_deg;  ok = true;
    otherwise
        error('Unknown inputSource "%s".', inputSource);
end
if It <= 0 || It >= 1
    error('Immersion ratio It must be between 0 and 1.');
end

%% --- 3. Wet-arc geometry (same for every case at a given immersion) ---
re_R  = max(0.7, 1 - It);                    % effective radius / R (tip only wet at low It)
a     = acos((1 - 2*It) / re_R);             % half-angle of wet arc at r_e (rad)
g_h   = sin(a) / a;                          % side factor (uniform load)
g_v   = (sin(a) - a*cos(a)) / a^2;           % vertical factor per unit beta

%% --- 4. Forces per case ---
n = numel(D);
F_side = nan(n,1);  F_vert = nan(n,1);  T_fwd = nan(n,1);  F_up = nan(n,1);
c_used = nan(n,1);  b_used = nan(n,1);  Notes = repmat({''}, n, 1);

for k = 1:n
    tag = sprintf('V=%.1f kn, P/D=%.2f, D=%.3f m', V(k), PD(k), D(k));
    cautions = {};
    if ~ok(k) && ~includeInvalid
        Notes{k} = 'operating point NOT VALID in the propeller results - skipped';
        continue
    end
    if T(k) <= 0
        Notes{k} = 'thrust <= 0 - forces not computed';
        warning('%s: %s', tag, Notes{k});
        continue
    end
    if ~ok(k)
        cautions{end+1} = 'operating point NOT VALID in the propeller results';
    end

    [c_used(k), b_used(k), clamped] = forceCalibration(J(k) / PD(k), calibration);
    r_e = re_R * D(k) / 2;                   % effective radius (m)
    Ft  = Q(k) / r_e;                        % total tangential blade force (N)

    F_side(k) = c_used(k) * g_h * Ft;                    % horizontal (N)
    F_vert(k) = c_used(k) * b_used(k) * g_v * Ft;        % up, perpendicular to shaft (N)

    % Boat axes ([D] Fig. 36): thrust acts along the shaft, tilted up by psi
    T_fwd(k) = T(k) * cosd(psi(k)) - F_vert(k) * sind(psi(k));
    F_up(k)  = T(k) * sind(psi(k)) + F_vert(k) * cosd(psi(k));

    if It < 0.3 || It > 0.6
        cautions{end+1} = sprintf('immersion %.2f outside 0.3-0.6', It);
    end
    if clamped
        cautions{end+1} = sprintf('J/(P/D)=%.2f outside fitted 0.56-0.94 (held at limit)', J(k)/PD(k));
    end
    if F_side(k)/T(k) > 0.6 || F_vert(k)/T(k) > 0.6      % [D] Table 3: measured 0.2-0.5
        cautions{end+1} = 'force/thrust above measured range (lightly loaded, near zero thrust)';
    end
    Notes{k} = strjoin(cautions, '; ');
    for m = 1:numel(cautions), fprintf('Note (%s): %s\n', tag, cautions{m}); end
end

%% --- 5. Display ---
fprintf('\n--- SIDE & VERTICAL FORCES (mean, immersion %.2f, %s) ---\n', It, calibration);
fprintf('%6s %6s %6s %6s %5s %9s %8s %8s %7s %7s %9s %8s\n', 'V kn', 'P/D', 'D (m)', 'J', ...
        'psi', 'Thrust N', 'Side N', 'Vert N', 'Side/T', 'Vert/T', 'Fwd N', 'Up N');
nShown = 0;
for k = 1:n
    if isnan(F_side(k)), continue; end
    nShown = nShown + 1;
    fprintf('%6.1f %6.2f %6.3f %6.3f %5.1f %9.1f %8.1f %8.1f %7.2f %7.2f %9.1f %8.1f\n', ...
            V(k), PD(k), D(k), J(k), psi(k), T(k), F_side(k), F_vert(k), ...
            F_side(k)/T(k), F_vert(k)/T(k), T_fwd(k), F_up(k));
end
if nShown < n
    fprintf('(%d of %d operating points skipped: not valid or no thrust - see Notes in %s)\n', ...
            n - nShown, n, outFile);
end
fprintf(['Caveat: model is our own construction; constants fitted to one propeller,\n' ...
         '        data read manually from figures - see CAVEATS at the top of this file.\n']);

%% --- 6. Export ---
forcesTable = table(V, PD, D, J, psi, T, Q, F_side, F_vert, F_side./T, F_vert./T, ...
                    T_fwd, F_up, c_used, b_used, Notes, ...
    'VariableNames', {'Speed_kn','PD_Ratio','Diameter_m','Advance_Coefficient', ...
                      'Shaft_angle_deg','Thrust_N','Torque_Nm','Side_N','Vertical_N', ...
                      'Side_over_T','Vertical_over_T','Forward_boat_N','Up_boat_N', ...
                      'c','beta','Notes'});
writetable(forcesTable, outFile);

%% --- Local functions ---
function R = runPropellerScript(scriptName)
% Runs the propeller script inside this function, so its "clear" only clears this
% function's workspace (not the inputs above), and returns its results table.
if exist(scriptName, 'file') ~= 2
    error('Cannot find %s.m - keep it in the same folder as this file.', scriptName);
end
run(scriptName);
R = resultsTable;   % written by the propeller script (section 6)
end

function x = tableColumn(R, name, default)
% Column "name" of table R, or "default" repeated when an older table lacks it.
if ismember(name, R.Properties.VariableNames)
    x = R.(name);
else
    x = repmat(default, height(R), 1);
end
end

function b = toLogical(x)
% Valid flags can come back from a spreadsheet as logical, numbers or text.
if islogical(x)
    b = x;
elseif isnumeric(x)
    b = x ~= 0;
else
    b = strcmpi(string(x), "true") | string(x) == "1";
end
end

function [c, beta, clamped] = forceCalibration(Jn, mode)
% Returns c and beta for normalised advance coefficient Jn = J/(P/D).
% CAVEAT (1): the Rose et al. points below were READ MANUALLY from [D] Fig. 37
% (approximate). c and beta are then computed from them with the same model,
% so the fit is visible here rather than hidden in fixed numbers.
clamped = false;
switch mode
    case 'maxEff'                       % CAVEAT (2): near max efficiency
        c = 0.63;  beta = 1.2;
    case 'table'
        PD_R  = 1.6;   It_R = 0.47;      % [R] propeller: 4 blades, P/D 1.6, 8 deg shaft
        %          J=0.9   1.0   1.1   1.2   1.3   1.4   1.5
        J_R    = [0.90  1.00  1.10  1.20  1.30  1.40  1.50];
        eta_R  = [0.50  0.52  0.54  0.56  0.60  0.61  0.60];   % efficiency (read manually)
        side_R = [0.20  0.22  0.25  0.29  0.36  0.43  0.50];   % Fy/Fz (read manually)
        vert_R = [0.20  0.25  0.32  0.36  0.36  0.34  0.33];   % Fx/Fz (read manually)

        re_R = max(0.7, 1 - It_R);
        a_R  = acos((1 - 2*It_R) / re_R);
        gh_R = sin(a_R) / a_R;
        gv_R = (sin(a_R) - a_R*cos(a_R)) / a_R^2;
        Ft_over_T = J_R ./ (2*pi .* eta_R .* (re_R/2));      % (Q/r_e)/T = J/(2*pi*eta*r_e/D)
        c_tab = side_R ./ (gh_R .* Ft_over_T);              % -> 0.36 ... 0.66
        b_tab = (vert_R ./ side_R) ./ (gv_R / gh_R);        % -> 1.1 ... 2.2

        Jn_tab = J_R / PD_R;                                 % 0.56 ... 0.94
        clamped = Jn < Jn_tab(1) || Jn > Jn_tab(end);
        Jq   = min(max(Jn, Jn_tab(1)), Jn_tab(end));
        c    = interp1(Jn_tab, c_tab, Jq);
        beta = interp1(Jn_tab, b_tab, Jq);
    otherwise
        error('Unknown calibration "%s".', mode);
end
end
