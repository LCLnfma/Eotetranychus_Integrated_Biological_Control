%% =========================================================
%INTEGRATED CONTROL:
% Beauveria bassiana + Neoseiulus californicus
% Gradual release of the predator from sachets
%
% Global model for Eotetranychus sp.
% Stages:
% x = [E L1 L2 L3 Am Af1 Af2 F P]'
%
% F : viable load of B. bassiana [CFU cm^-2]
% P : active adult females of N. californicus [females leaf^-1]
%
% Fungus:
%F(t_k^+) = F(t_k^-) + rho_B
%
% Sachet:
% Installation occurs at time tau, but P(t) does NOT receive an instantaneous boost.
% Individuals are introduced gradually via
% rho_S * n_S * u_S(t-tau).
%
% A(t) = L1+L2+L3+Am+Af1+Af2 [mobile mites leaf^-1]
% ============================================================

clear; clc; close all;
% Set to true to run only the individual control scenarios described
% in Section 3.1, without executing the 84 integrated control scenarios.
RUN_SECTION31 = true;  % false: run the integrated scenarios instead

%% =========================================================
%DATA AND GENERAL CONFIGURATION
% =========================================================
script_dir = fileparts(mfilename('fullpath'));
repo_dir = fileparts(script_dir);
base_dir = fullfile(repo_dir,'data');
results_dir = fullfile(repo_dir,'results');
figures_dir = fullfile(repo_dir,'figures');
if ~isfolder(results_dir), mkdir(results_dir); end
if ~isfolder(figures_dir), mkdir(figures_dir); end
% The original input CSV filenames and column names are retained.

file_counts = fullfile(base_dir, 'E_kankitus.csv');
file_temp   = fullfile(base_dir, 'temperatura_tepe.csv');
file_post   = fullfile(base_dir, 'posterior_Global_with_p.csv');

DT = 0.5;
start_date = datetime(2024,4,1);

FILE_COUNTS = readtable(file_counts);
FILE_TEMP   = readtable(file_temp);

[df, t_days, T_daily, y_obs, t_obs_days, all_dates] = ...
    prepare_data(FILE_COUNTS, FILE_TEMP);

t_eval = t_days(1):DT:t_days(end);
model_dates = start_date + days(t_eval);
observation_dates    = start_date + days(t_obs_days);

%% =========================================================
% FUNGAL PARAMETERS: Beauveria bassiana
% =========================================================
fungus.b_B     = 2.0e-4;       % cm^2 CFU^-1
fungus.delta   = 0.08;         % d^-1
fungus.Topt    = 27.5;         % degrees C
fungus.sigma   = 5.0;          % degrees C

% Pest adults: approximate maximum fungal mortality = 0.30 d^-1
fungus.muM     = 0.30;         % d^-1
fungus.kappa_M = fungus.b_B * fungus.muM;      % 6.0e-5 cm^2 CFU^-1 d^-1

% Mobile immature stages: kappa_I = 0.78 kappa_M
fungus.rI      = 0.78;
fungus.kappa_I = fungus.rI * fungus.kappa_M;  % 4.68e-5

% Effective susceptibility of N. californicus to B. bassiana
fungus.kappa_P = 5.0e-5;       % cm^2 CFU^-1 d^-1

% Magnitude of the fungal impulse
rho_B = 5000;                  % CFU cm^-2 per application

%% =========================================================
% PARAMETERS FOR THE PREDATOR *N. californicus*
% =========================================================
pred.muP = 0.028;              % d^-1, effective basal loss rate

% ---------------------------------------------------------
% Gradual release from sachets
% Solano-Rojas et al. (logistic form) + adjustment based on Shimoda et al.
% ---------------------------------------------------------
pred.KS   = 2040.9;            % individuals per sachet, asymptotic cumulative release
pred.CS0 = 0.458186;
pred.rS  = 0.508528;
% Effective establishment coefficient / tree-to-leaf scaling factor
pred.rhoS = 2.0e-5;            % (females leaf^-1)/(individuals tree^-1)
pred.rhoS_range = [1.0e-5 3.0e-5]; % initial exploratory range (not the final PRCC bounds)

% ---------------------------------------------------------
% Mean measured peach leaf area
% ---------------------------------------------------------
pred.AH = 22.1830809;          % cm^2 per leaf

% ---------------------------------------------------------
% Functional response: egg, larva, protonymph, deutonymph
%Zheng et al. (2017): 3.5 cm diameter disk
% ---------------------------------------------------------
pred.Ae_imm = pi*(3.5/2)^2;    % 9.6211 cm^2

a_lit_h = [0.184, 0.119, 0.148, 0.033];  % h^-1
h_lit_h = [1.907, 0.537, 1.127, 0.714];  % h

% Rescaling from the experimental arena to a whole leaf and from hours to days:
a_imm = 24 .* a_lit_h .* (pred.Ae_imm/pred.AH);
h_imm = h_lit_h ./ 24;

pred.aE  = a_imm(1);
pred.aL1 = a_imm(2);
pred.aL2 = a_imm(3);
pred.aL3 = a_imm(4);

pred.hE  = h_imm(1);
pred.hL1 = h_imm(2);
pred.hL2 = h_imm(3);
pred.hL3 = h_imm(4);

% ---------------------------------------------------------
% Functional response in adults: Cedola et al.
%Approximate experimental arena area: 6.25 cm^2
%a_A = 0.01 h^-1; h_A = average(4.42, 4.47) h
% ---------------------------------------------------------
pred.Ae_A = 6.25;              % cm^2
pred.aA   = 24 * 0.01 * (pred.Ae_A/pred.AH);
pred.hA   = mean([4.42,4.47]) / 24;

fprintf('\nLEAF-SCALE FUNCTIONAL RESPONSE PARAMETERS\n');
fprintf('aE  = %.6f d^-1, hE  = %.6f d\n', pred.aE,  pred.hE);
fprintf('aL1 = %.6f d^-1, hL1 = %.6f d\n', pred.aL1, pred.hL1);
fprintf('aL2 = %.6f d^-1, hL2 = %.6f d\n', pred.aL2, pred.hL2);
fprintf('aL3 = %.6f d^-1, hL3 = %.6f d\n', pred.aL3, pred.hL3);
fprintf('aA  = %.6f d^-1, hA  = %.6f d\n', pred.aA,  pred.hA);

fprintf('\nSACHET RELEASE PARAMETERS\n');
fprintf('KS   = %.1f individuals/sachet\n', pred.KS);
fprintf('CS0  = %.6f individuals/sachet\n', pred.CS0);
fprintf('rS   = %.6f d^-1\n', pred.rS);
fprintf('rhoS = %.2e (females leaf^-1)/(individuals tree^-1)\n', pred.rhoS);

%% =========================================================
% APPLICATION SCENARIOS FOR THE FUNGUS
% =========================================================
idx_early = find(y_obs > 0, 1, 'first');
if isempty(idx_early)
    error('No positive observation was found to define the early intervention.');
end
t_early = t_obs_days(idx_early);

late_start_date = datetime(2024,6,1);
t_late = days(late_start_date - start_date);

regimens = struct([]);

regimens(1).name = 'Early_5d';
regimens(1).label = 'Early intervention, 2 applications 5 days apart';
regimens(1).times = [t_early, t_early + 5];

regimens(2).name = 'Early_7d';
regimens(2).label = 'Early intervention, 2 applications 7 days apart';
regimens(2).times = [t_early, t_early + 7];

regimens(3).name = 'Late_5d';
regimens(3).label = 'Late intervention, 2 applications 5 days apart';
regimens(3).times = [t_late, t_late + 5];

regimens(4).name = 'Late_7d';
regimens(4).label = 'Late intervention, 2 applications 7 days apart';
regimens(4).times = [t_late, t_late + 7];

fprintf('\nEarly intervention: day %.1f (%s)\n', ...
    t_early, char(start_date + days(t_early)));
fprintf('Late intervention:  day %.1f (%s)\n', ...
    t_late, char(start_date + days(t_late)));

%% =========================================================
% SACHET INSTALLATION SCENARIOS
% =========================================================
% Delta = time between the second application of *B. bassiana* and the
% placement of the sachets.
% 0–6 days: a window directly related to the compatibility study.
% 8–12 days: an additional time interval explored mechanistically.
Delta_values = [0 2 4 6 8 10 12];

% Number of sachets per tree.
% 1 and 3 fall within the range used in pear studies;
% 6 is included as an intensification scenario.
nS_values = [1 3 6];

%% =========================================================
% INITIAL CONDITIONS
% =========================================================
% [E L1 L2 L3 Am Af1 Af2 F P]
x0 = [20; 0; 0; 0; 0; 10; 0; 0; 0];

%% =========================================================
% POSTERIOR SAMPLES (500)
% =========================================================
post = readtable(file_post);
nsamp = min(500, height(post));

rng(1);
idx = randperm(height(post), nsamp);
post_sub = post(idx,:);

%% =========================================================
% NO-CONTROL SCENARIO
% =========================================================
A_all_base = zeros(nsamp, length(t_eval));

for j = 1:nsamp
    pars_i = posterior_parameters(post_sub,j);

    result_base_i = simulate_integrated_sachets( ...
        t_eval, T_daily, pars_i, fungus, pred, x0, ...
        [], 0.0, [], 0);

    A_i = mobile_population(result_base_i.x);
    A_all_base(j,:) = interp1( ...
        result_base_i.t, A_i, t_eval, 'linear', 'extrap');
end

A_base_mean = mean(A_all_base,1);
A_base_lo   = prctile(A_all_base,2.5,1);
A_base_hi   = prctile(A_all_base,97.5,1);
%% Individual control treatments 
if RUN_SECTION31

    fprintf('\n====================================================\n');
    fprintf('RESULTS 3.1: INDIVIDUAL CONTROL AGENTS\n');
    fprintf('====================================================\n');

    % -------------------------------------------------------
    % Representative strategies
%
% Early:
%   Early_7d, Delta = 10 d, nS = 6
%
% Late:
%   Late_5d, Delta = 10 d, nS = 6
    % -------------------------------------------------------

    app_early = regimens(2).times;   % Early_7d
    tau_early = app_early(end) + 10;

    app_late = regimens(3).times;    %Late_5d
    tau_late = app_late(end) + 10;

    nS31 = 6;

    % -------------------------------------------------------
    % Configurations:
    % 1 = Beauveria only - early
    % 2 = Beauveria only - late
    % 3 = Predator only - early
    % 4 = Predator only - late
    % -------------------------------------------------------

    names31 = { ...
        'B. bassiana only - early'; ...
        'B. bassiana only - late'; ...
        'N. californicus only - early'; ...
        'N. californicus only - late'};

    Amean31 = cell(4,1);

    summary31_rows = {};

    for cc = 1:4

        % ---------------------------------------------------
        % Define each individual treatment
        % ---------------------------------------------------
        switch cc

            case 1
                app_times31 = app_early;
                rhoB31 = rho_B;
                tau31 = [];
                nS_current = 0;

            case 2
                app_times31 = app_late;
                rhoB31 = rho_B;
                tau31 = [];
                nS_current = 0;

            case 3
                app_times31 = [];
                rhoB31 = 0.0;
                tau31 = tau_early;
                nS_current = nS31;

            case 4
                app_times31 = [];
                rhoB31 = 0.0;
                tau31 = tau_late;
                nS_current = nS31;
        end

        % ---------------------------------------------------
        % Posterior uncertainty in the pest population
        % ---------------------------------------------------
        A_all_31 = zeros(nsamp,length(t_eval));

        peak_vec31 = zeros(nsamp,1);
        auc_vec31  = zeros(nsamp,1);
        Rauc_vec31 = zeros(nsamp,1);

        for j = 1:nsamp

            pars_i = posterior_parameters(post_sub,j);

            result_i = simulate_integrated_sachets( ...
                t_eval,T_daily,pars_i,fungus,pred,x0, ...
                app_times31,rhoB31,tau31,nS_current);

            A_i = mobile_population(result_i.x);

            A_interp = interp1( ...
                result_i.t,A_i,t_eval,'linear','extrap');

            A_all_31(j,:) = A_interp;

            m = control_metrics( ...
                t_eval,A_all_base(j,:),A_interp);

            peak_vec31(j) = m.peak_ctrl;
            auc_vec31(j)  = m.auc_ctrl;
            Rauc_vec31(j) = m.auc_reduction_pct;
        end

      
        Amean31{cc} = mean(A_all_31,1);

    
        q_peak = prctile(peak_vec31,[2.5 50 97.5]);
        q_auc  = prctile(auc_vec31,[2.5 50 97.5]);
        q_Rauc = prctile(Rauc_vec31,[2.5 50 97.5]);

        % ---------------------------------------------------
        % Predator metrics
% Calculated only in cases 3 and 4.
% P(t) does not depend on the posterior parameters
% of the pest.
        % ---------------------------------------------------
        if cc >= 3

            pars_ref = posterior_parameters(post_sub,1);

            result_P = simulate_integrated_sachets( ...
                t_eval,T_daily,pars_ref,fungus,pred,x0, ...
                [],0.0,tau31,nS_current);

            P31 = interp1( ...
                result_P.t,result_P.x(9,:), ...
                t_eval,'linear','extrap');

            pm31 = predator_metrics(t_eval,P31);

            Pmax31 = pm31.Pmax;
            AUC_P31 = pm31.aucP;

        else

            Pmax31 = 0;
            AUC_P31 = 0;
        end

        summary31_rows(end+1,:) = { ...
            string(names31{cc}), ...
            q_peak(2),q_peak(1),q_peak(3), ...
            q_auc(2),q_auc(1),q_auc(3), ...
            q_Rauc(2),q_Rauc(1),q_Rauc(3), ...
            Pmax31,AUC_P31};
    end


    %% -------------------------------------------------------
    % UNCONTROLLED reference
    % --------------------------------------------------------

    peak_base_vec = max(A_all_base,[],2);
    auc_base_vec  = zeros(nsamp,1);

    for j = 1:nsamp
        auc_base_vec(j) = trapz(t_eval,A_all_base(j,:));
    end

    q_peak0 = prctile(peak_base_vec,[2.5 50 97.5]);
    q_auc0  = prctile(auc_base_vec,[2.5 50 97.5]);

    summary31_rows = [ ...
        {'No control', ...
         q_peak0(2),q_peak0(1),q_peak0(3), ...
         q_auc0(2),q_auc0(1),q_auc0(3), ...
         0,0,0, ...
         0,0}; ...
        summary31_rows];


    %% -------------------------------------------------------
    % FINAL TABLE
    % --------------------------------------------------------

    summary_section31 = cell2table( ...
        summary31_rows, ...
        'VariableNames',{ ...
        'treatment', ...
        'peak_med','peak_lo','peak_hi', ...
        'auc_med','auc_lo','auc_hi', ...
        'R_AUC_med','R_AUC_lo','R_AUC_hi', ...
        'Pmax','AUC_P'});

    disp(summary_section31);

    writetable( ...
        summary_section31, ...
        fullfile(results_dir,'summary_section31_individual_controls.csv'));


    %% -------------------------------------------------------
    % FIGURE FOR SECTION 3.1
    % -------------------------------------------------------

    figure('Color','w','Position',[100 100 1250 480]);

    % -------------------- Early -----------------------------
    subplot(2,1,1);
    hold on
    ax = gca;
    ax.LineStyleOrder = {'-'};
    %95% interval
    fill([model_dates fliplr(model_dates)],...
        [A_base_lo fliplr(A_base_hi)],...
        [0.75 0.85 1.00],...
        'EdgeColor','none',...
        'FaceAlpha',0.30,...
        'HandleVisibility','off');
    %Mean no-control trajectory
    plot(model_dates,A_base_mean, ...
     'Color',[0 0.4470 0.7410], ...
     'LineStyle','-', ...
     'LineWidth',2.2);

    plot(model_dates,Amean31{1}, ...
        '--','LineWidth',2.0);

    plot(model_dates,Amean31{3}, ...
        '-.','LineWidth',2.0);

    scatter(observation_dates,y_obs,25,'k','filled');

    xline(start_date + days(app_early(1)),':');
    xline(start_date + days(app_early(2)),':');
    xline(start_date + days(tau_early),'--');

    ylabel('Mobile mites per leaf');
    xlabel('Date');

    title('a) Early intervention');

    legend( ...
        'No control', ...
        'B. bassiana only', ...
        'N. californicus only', ...
        'Observed data', ...
        '95% interval',...
        'Location','best');

    grid on
    box on


    % -------------------- Late ------------------------------
    subplot(2,1,2);
    hold on
    ax = gca;
    ax.LineStyleOrder = {'-'};
    %95% interval
    fill([model_dates fliplr(model_dates)],...
        [A_base_lo fliplr(A_base_hi)],...
        [0.75 0.85 1.00],...
        'EdgeColor','none',...
        'FaceAlpha',0.30,...
        'HandleVisibility','off');
    %Mean no-control trajectory
    plot(model_dates,A_base_mean, ...
     'Color',[0 0.4470 0.7410], ...
     'LineStyle','-', ...
     'LineWidth',2.2);

    plot(model_dates,Amean31{2}, ...
        '--','LineWidth',2.0);

    plot(model_dates,Amean31{4}, ...
        '-.','LineWidth',2.0);

    scatter(observation_dates,y_obs,25,'k','filled');

    xline(start_date + days(app_late(1)),':');
    xline(start_date + days(app_late(2)),':');
    xline(start_date + days(tau_late),'--');

    ylabel('Mobile mites per leaf');
    xlabel('Date');

    title('b) Late intervention');

    legend( ...
        'No control', ...
        'B. bassiana only', ...
        'N. californicus only', ...
        'Observed data', ...
        '95% interval', ...
        'Location','best');

    grid on
    box on

    exportgraphics( ...
        gcf, ...
        fullfile(figures_dir,'only_control.pdf'), ...
        'Resolution',300);


    fprintf('\nFiles created for Section 3.1:\n');
    fprintf('  summary_section31_individual_controls.csv\n');
    fprintf('  only_control.pdf\n');
    fprintf('\nThe program stops here; the 84 integrated scenarios are not simulated.\n');

    return
end

%% =========================================================
% FIRST TEST RUN
% =========================================================
% A test run is recommended before running all 84 combinations.
%
% Test scenario:
%   - early intervention
%   - 2 applications 5 days apart
%   - sachets installed 6 days after the second application
%   - 3 sachets per tree

RUN_FULL_GRID = true;

test_regimen_idx = 1;
test_Delta = 6;
test_nS = 3;

if ~RUN_FULL_GRID
    regimen_test = regimens(test_regimen_idx);
    tau_test = regimen_test.times(end) + test_Delta;

    A_all_test = zeros(nsamp,length(t_eval));
    F_all_test = zeros(nsamp,length(t_eval));
    P_all_test = zeros(nsamp,length(t_eval));

    peak_vec = zeros(nsamp,1);
    auc_vec  = zeros(nsamp,1);
    redp_vec = zeros(nsamp,1);
    reda_vec = zeros(nsamp,1);
    delay_vec = zeros(nsamp,1);

    for j = 1:nsamp
        pars_i = posterior_parameters(post_sub,j);

        result_i = simulate_integrated_sachets( ...
            t_eval, T_daily, pars_i, fungus, pred, x0, ...
            regimen_test.times, rho_B, tau_test, test_nS);

        A_i = mobile_population(result_i.x);
        A_interp = interp1(result_i.t,A_i,t_eval,'linear','extrap');
        F_interp = interp1(result_i.t,result_i.x(8,:),t_eval,'linear','extrap');
        P_interp = interp1(result_i.t,result_i.x(9,:),t_eval,'linear','extrap');

        A_all_test(j,:) = A_interp;
        F_all_test(j,:) = F_interp;
        P_all_test(j,:) = P_interp;

        m = control_metrics(t_eval,A_all_base(j,:),A_interp);
        peak_vec(j)  = m.peak_ctrl;
        auc_vec(j)   = m.auc_ctrl;
        redp_vec(j)  = m.peak_reduction_pct;
        reda_vec(j)  = m.auc_reduction_pct;
        delay_vec(j) = m.peak_delay_days;
    end

   
    P_test = P_all_test(1,:);
    F_test = F_all_test(1,:);

    pm_int = predator_metrics(t_eval,P_test);

    % Predator-only reference: same nS and tau, without B. bassiana
    pars_ref = posterior_parameters(post_sub,1);
    result_Psolo = simulate_integrated_sachets( ...
        t_eval,T_daily,pars_ref,fungus,pred,x0, ...
        [],0.0,tau_test,test_nS);
    P_solo = interp1(result_Psolo.t,result_Psolo.x(9,:), ...
        t_eval,'linear','extrap');
    pm_solo = predator_metrics(t_eval,P_solo);

    compat_test = compatibility_auc(pm_int.aucP,pm_solo.aucP);
    F_tau_test = interp1(t_eval,F_test,tau_test,'linear','extrap');

    A_test_mean = mean(A_all_test,1);
    A_test_lo   = prctile(A_all_test,2.5,1);
    A_test_hi   = prctile(A_all_test,97.5,1);

    fprintf('\n===============================================\n');
    fprintf('INTEGRATED CONTROL TEST WITH SACHETS\n');
    fprintf('Regimen: %s\n', regimen_test.label);
    fprintf('Applications: %s\n', mat2str(regimen_test.times));
    fprintf('Delta = %.1f d\n', test_Delta);
    fprintf('Sachet installation: day %.1f (%s)\n', ...
        tau_test, char(start_date + days(tau_test)));
    fprintf('nS = %d sachets/tree\n', test_nS);

    q = prctile(peak_vec,[2.5 50 97.5]);
    fprintf('Controlled pest peak = %.2f [%.2f, %.2f]\n',q(2),q(1),q(3));

    q = prctile(redp_vec,[2.5 50 97.5]);
    fprintf('Peak reduction = %.2f [%.2f, %.2f] %%\n',q(2),q(1),q(3));

    q = prctile(auc_vec,[2.5 50 97.5]);
    fprintf('Controlled pest AUC = %.2f [%.2f, %.2f]\n',q(2),q(1),q(3));

    q = prctile(reda_vec,[2.5 50 97.5]);
    fprintf('AUC reduction = %.2f [%.2f, %.2f] %%\n',q(2),q(1),q(3));

    q = prctile(delay_vec,[2.5 50 97.5]);
    fprintf('Peak delay = %.2f [%.2f, %.2f] d\n',q(2),q(1),q(3));

    fprintf('Integrated Pmax = %.4f females/leaf\n',pm_int.Pmax);
    fprintf('Integrated AUC_P = %.4f female-days/leaf\n',pm_int.aucP);
    fprintf('Predator-only AUC_P = %.4f female-days/leaf\n',pm_solo.aucP);
    fprintf('AUC compatibility = %.2f %%\n',compat_test);
    fprintf('F(tau) = %.2f CFU cm^-2\n',F_tau_test);

    % ------------------------------------------------------
    % TEST FIGURE
    % ------------------------------------------------------
    figure('Position',[100 100 1100 850]);

    subplot(3,1,1); hold on
    fill([model_dates fliplr(model_dates)], ...
         [A_base_lo fliplr(A_base_hi)], ...
         [0.85 0.90 1.00], ...
         'EdgeColor','none','FaceAlpha',0.30);
    plot(model_dates,A_base_mean,'b-','LineWidth',2.2);
    plot(model_dates,A_test_mean,'r-','LineWidth',2.2);
    scatter(observation_dates,y_obs,30,'k','filled');

    for k = 1:length(regimen_test.times)
        xline(start_date + days(regimen_test.times(k)), '--k');
    end
    xline(start_date + days(tau_test), ':k','Sachet installation');

    ylabel('Mobile mites per leaf');
    legend('No-control 95% interval','No control','Integrated control','Observed data', ...
        'Location','best');
    title('Integrated control test with gradual release');
    grid on

    subplot(3,1,2); hold on
    plot(model_dates,F_test,'LineWidth',2.0);
    for k = 1:length(regimen_test.times)
        xline(start_date + days(regimen_test.times(k)), '--k');
    end
    xline(start_date + days(tau_test), ':k','Sachet installation');
    ylabel('F(t) [CFU cm^{-2}]');
    title('Viable fungal load');
    grid on

    subplot(3,1,3); hold on
    plot(model_dates,P_test,'LineWidth',2.0);
    plot(model_dates,P_solo,'--','LineWidth',1.8);
    xline(start_date + days(tau_test), ':k','Sachet installation');
    ylabel('P(t) [females/leaf]');
    xlabel('Date');
    title('N. californicus');
    legend('Integrated','Predator only','Location','best');
    grid on
end

%% =========================================================
% COMPLETE MATRIX OF SCENARIOS
% =========================================================
% 4 schedules x 7 delay values x 3 sachet release intensities = 84 scenarios.
%
% metrics:
%   - Pest peak and peak reduction
%   - Pest AUC and AUC reduction
%   - Peak delay
%   - Pmax
%   - Integrated AUC_P
%   - AUC_P with predator only
%   - Compatibility AUC = 100 * AUC_P,integrated / AUC_P,only
%   - F(tau), as a diagnostic for exposure at the time of sachet installation
%


if RUN_FULL_GRID

    summary_rows = {};

    for rr = 1:length(regimens)
        app_times = regimens(rr).times;

        for dd = 1:length(Delta_values)
            Delta = Delta_values(dd);
            tau_sachet = app_times(end) + Delta;

            for ss = 1:length(nS_values)
                nS = nS_values(ss);

                A_all_ctrl = zeros(nsamp,length(t_eval));

                peak_ctrl_vec = zeros(nsamp,1);
                peak_red_vec  = zeros(nsamp,1);
                auc_ctrl_vec  = zeros(nsamp,1);
                auc_red_vec   = zeros(nsamp,1);
                delay_vec     = zeros(nsamp,1);

                % --------------------------------------------------
                % P and F trajectories for this management approach. 
% They are independent of the posterior pest parameters.
                % --------------------------------------------------
                pars_ref = posterior_parameters(post_sub,1);

                result_ref_int = simulate_integrated_sachets( ...
                    t_eval,T_daily,pars_ref,fungus,pred,x0, ...
                    app_times,rho_B,tau_sachet,nS);

                P_int = interp1(result_ref_int.t,result_ref_int.x(9,:), ...
                    t_eval,'linear','extrap');
                F_int = interp1(result_ref_int.t,result_ref_int.x(8,:), ...
                    t_eval,'linear','extrap');

                pm_int = predator_metrics(t_eval,P_int);

                result_ref_Psolo = simulate_integrated_sachets( ...
                    t_eval,T_daily,pars_ref,fungus,pred,x0, ...
                    [],0.0,tau_sachet,nS);

                P_solo = interp1(result_ref_Psolo.t,result_ref_Psolo.x(9,:), ...
                    t_eval,'linear','extrap');
                pm_solo = predator_metrics(t_eval,P_solo);

                compat_auc = compatibility_auc(pm_int.aucP,pm_solo.aucP);
                F_tau = interp1(t_eval,F_int,tau_sachet,'linear','extrap');

                % --------------------------------------------------
                % Posterior uncertainty in the population model
                % --------------------------------------------------
                for j = 1:nsamp
                    pars_i = posterior_parameters(post_sub,j);

                    result_i = simulate_integrated_sachets( ...
                        t_eval,T_daily,pars_i,fungus,pred,x0, ...
                        app_times,rho_B,tau_sachet,nS);

                    A_i = mobile_population(result_i.x);
                    A_interp = interp1( ...
                        result_i.t,A_i,t_eval,'linear','extrap');
                    A_all_ctrl(j,:) = A_interp;

                    m = control_metrics( ...
                        t_eval,A_all_base(j,:),A_interp);

                    peak_ctrl_vec(j) = m.peak_ctrl;
                    peak_red_vec(j)  = m.peak_reduction_pct;
                    auc_ctrl_vec(j)  = m.auc_ctrl;
                    auc_red_vec(j)   = m.auc_reduction_pct;
                    delay_vec(j)     = m.peak_delay_days;
                end

                q_peak  = prctile(peak_ctrl_vec,[2.5 50 97.5]);
                q_pred  = prctile(peak_red_vec,[2.5 50 97.5]);
                q_auc   = prctile(auc_ctrl_vec,[2.5 50 97.5]);
                q_ared  = prctile(auc_red_vec,[2.5 50 97.5]);
                q_delay = prctile(delay_vec,[2.5 50 97.5]);

                summary_rows(end+1,:) = { ...
                    string(regimens(rr).name), ...
                    app_times(1), ...
                    app_times(2), ...
                    Delta, ...
                    tau_sachet, ...
                    nS, ...
                    q_peak(2), q_peak(1), q_peak(3), ...
                    q_pred(2), q_pred(1), q_pred(3), ...
                    q_auc(2), q_auc(1), q_auc(3), ...
                    q_ared(2), q_ared(1), q_ared(3), ...
                    q_delay(2), q_delay(1), q_delay(3), ...
                    pm_int.Pmax, ...
                    pm_int.aucP, ...
                    pm_solo.aucP, ...
                    compat_auc, ...
                    F_tau};
            end
        end
    end

    summary_integrated = cell2table(summary_rows, ...
        'VariableNames',{ ...
        'regimen','t1','t2','Delta','tau_sachet','nS', ...
        'peak_med','peak_lo','peak_hi', ...
        'peak_reduction_med','peak_reduction_lo','peak_reduction_hi', ...
        'auc_med','auc_lo','auc_hi', ...
        'auc_reduction_med','auc_reduction_lo','auc_reduction_hi', ...
        'peak_delay_med','peak_delay_lo','peak_delay_hi', ...
        'Pmax','aucP_integrated','aucP_predator_only', ...
        'compatibility_auc','F_tau'});

    %% =====================================================
    % PARETO SEPARATED: EARLY AND LATE
    % =====================================================
    % Objectives: % maximize R AUC % maximize C_P^AUC % minimize nS

    isEarly = contains(string(summary_integrated.regimen), ...
                       "Early",'IgnoreCase',true);
    isLate = contains(string(summary_integrated.regimen), ...
                      "Late",'IgnoreCase',true);

    early_all = summary_integrated(isEarly,:);
    late_all  = summary_integrated(isLate,:);

    [pareto_early, best_early, early_scored] = pareto_group(early_all);
    [pareto_late,  best_late,  late_scored]  = pareto_group(late_all);

    fprintf('\n====================================================\n');
    fprintf('EARLY PARETO FRONT: %d SCENARIOS\n', ...
            height(pareto_early));
    fprintf('TWO BEST EARLY COMPROMISE SOLUTIONS\n');
    fprintf('====================================================\n');

    disp(best_early(:,{ ...
        'regimen','Delta','tau_sachet','nS', ...
        'auc_reduction_med','compatibility_auc','Pmax','Dideal'}));

    fprintf('\n====================================================\n');
    fprintf('LATE PARETO FRONT: %d SCENARIOS\n', ...
            height(pareto_late));
    fprintf('TWO BEST LATE COMPROMISE SOLUTIONS\n');
    fprintf('====================================================\n');

    disp(best_late(:,{ ...
        'regimen','Delta','tau_sachet','nS', ...
        'auc_reduction_med','compatibility_auc','Pmax','Dideal'}));

    % Save files
    writetable(summary_integrated,fullfile(results_dir,'summary_integrated_sachets.csv'));
    writetable(pareto_early,fullfile(results_dir,'pareto_early_sachets.csv'));
    writetable(pareto_late,fullfile(results_dir,'pareto_late_sachets.csv'));

    %% =====================================================
    % PARETO FRONT PLOTS
    % =====================================================
    plotPareto2D(pareto_early,'Early',fullfile(figures_dir,'pareto_early_sachets'));
    plotPareto2D(pareto_late ,'Late'  ,fullfile(figures_dir,'pareto_late_sachets'));

    plotPareto3D(pareto_early,'Early',fullfile(figures_dir,'pareto_early_sachets_3D'));
    plotPareto3D(pareto_late ,'Late'  ,fullfile(figures_dir,'pareto_late_sachets_3D'));

    %% =====================================================
    % ADDITIONAL RANKINGS
    % =====================================================
    % Ranking for information only; the formal multiobjective method is Pareto analysis.
    summary_ranked = sortrows(summary_integrated, ...
        {'auc_reduction_med','compatibility_auc','nS'}, ...
        {'descend','descend','ascend'});

    summary_ranked.rank_global = (1:height(summary_ranked))';
    summary_ranked = movevars(summary_ranked,'rank_global','Before',1);
    writetable(summary_ranked,fullfile(results_dir,'summary_integrated_sachets_ranked.csv'));

    top10_auc = sortrows(summary_integrated, ...
        {'auc_reduction_med','compatibility_auc','nS'}, ...
        {'descend','descend','ascend'});
    top10_auc = top10_auc(1:min(10,height(top10_auc)),:);
    top10_auc.rank_auc = (1:height(top10_auc))';
    top10_auc = movevars(top10_auc,'rank_auc','Before',1);
    writetable(top10_auc,fullfile(results_dir,'top10_AUC_sachets.csv'));

    top10_peak = sortrows(summary_integrated, ...
        {'peak_reduction_med','auc_reduction_med','nS'}, ...
        {'descend','descend','ascend'});
    top10_peak = top10_peak(1:min(10,height(top10_peak)),:);
    top10_peak.rank_peak = (1:height(top10_peak))';
    top10_peak = movevars(top10_peak,'rank_peak','Before',1);
    writetable(top10_peak,fullfile(results_dir,'top10_peak_sachets.csv'));

    fprintf('\n===============================================\n');
    fprintf('TOP 10 SCENARIOS BY AUC REDUCTION\n');
    fprintf('===============================================\n');
    disp(top10_auc(:,{ ...
        'rank_auc','regimen','Delta','tau_sachet','nS', ...
        'peak_reduction_med','auc_reduction_med', ...
        'Pmax','aucP_integrated','compatibility_auc','F_tau'}));

    fprintf('\n===============================================\n');
    fprintf('TOP 10 SCENARIOS BY PEAK REDUCTION\n');
    fprintf('===============================================\n');
    disp(top10_peak(:,{ ...
        'rank_peak','regimen','Delta','tau_sachet','nS', ...
        'peak_reduction_med','auc_reduction_med', ...
        'Pmax','aucP_integrated','compatibility_auc','F_tau'}));

    %% =====================================================
    % WORST-CASE LATE SCENARIO, BASED ON THE SAME DISTANCE FROM THE IDEAL
    % =====================================================
    [~,iWorst] = max(late_scored.Dideal);
    worst_late = late_scored(iWorst,:);

    fprintf('\n====================================================\n');
    fprintf('LEAST FAVORABLE LATE SCENARIO BY DISTANCE TO THE IDEAL\n');
    fprintf('====================================================\n');
    disp(worst_late(:,{ ...
        'regimen','Delta','tau_sachet','nS', ...
        'auc_reduction_med','compatibility_auc','Pmax','Dideal'}));

    fprintf('\nFiles saved:\n');
    fprintf('  summary_integrated_sachets.csv\n');
    fprintf('  summary_integrated_sachets_ranked.csv\n');
    fprintf('  pareto_early_sachets.csv\n');
    fprintf('  pareto_late_sachets.csv\n');
    fprintf('  top10_AUC_sachets.csv\n');
    fprintf('  top10_peak_sachets.csv\n');
end

%% =========================================================
% FUNCTIONS
% =========================================================

function [df,t_days,T_daily,y_obs,t_obs_days,all_dates] = ...
    prepare_data(df_counts,df_temp)

    df_counts.Fechas = datetime(df_counts.Fechas);
    df_temp.Fecha    = datetime(df_temp.Fecha);

    df_counts.Fechas = dateshift(df_counts.Fechas,'start','day');
    df_temp.Fecha    = dateshift(df_temp.Fecha,'start','day');

    [~,ia] = unique(df_counts.Fechas,'last');
    df_counts = sortrows(df_counts(ia,:),'Fechas');

    [~,ib] = unique(df_temp.Fecha,'last');
    df_temp = sortrows(df_temp(ib,:),'Fecha');

    df_counts = renamevars(df_counts,'Fechas','Fecha');

    df = outerjoin( ...
        df_temp(:,{'Fecha','Temperatura'}), ...
        df_counts(:,{'Fecha','Promedio'}), ...
        'Keys','Fecha', ...
        'MergeKeys',true, ...
        'Type','left');

    df = sortrows(df,'Fecha');

    all_dates = df.Fecha;
    t_days = days(df.Fecha - df.Fecha(1));
    T_daily = df.Temperatura;

    obs_mask = ~isnan(df.Promedio);
    y_obs = df.Promedio(obs_mask);
    t_obs_days = days(df.Fecha(obs_mask) - df.Fecha(1));
end

function pars = get_pooled_parameters()

    pars.a_eL = 0.000309651; pars.p_eL = 0.283549;
    pars.a_L1 = 0.000591476; pars.p_L1 = 0.202752;
    pars.a_L2 = 0.000666829; pars.p_L2 = 0.235524;
    pars.a_L3 = 0.000373163; pars.p_L3 = 0.436374;
    pars.a_A  = 0.000108623; pars.p_A  = 0.300295;

    pars.k_mort    = 0.931427;
    pars.Tmax_mort = 23.264781;
    pars.rho_mort  = 11.843984;

    pars.a_beta   = NaN;
    pars.b_beta   = NaN;
    pars.k_beta   = NaN;
    pars.c2       = NaN;
    pars.G12_back = NaN;

    % Sex ratio for the pooled model (Riahi et al. 2011).
    % The value from the calibrated population model is retained.
    pars.SR = 0.76;
end

function pars = posterior_parameters(post_sub,j)
    pars = get_pooled_parameters();

    pars.a_beta   = post_sub.a_beta(j);
    pars.b_beta   = post_sub.b_beta(j);
    pars.k_beta   = post_sub.k_beta(j);
    pars.c2       = post_sub.c2(j);
    pars.G12_back = post_sub.a2(j);
end

function out = briere_rate(T,a,p,Tm,TM)
    if nargin < 4, Tm = 10.8; end
    if nargin < 5, TM = 35.0; end

    out = zeros(size(T));
    mask = (T > Tm) & (T < TM);

    out(mask) = a .* T(mask) .* (T(mask)-Tm) .* ...
                (TM-T(mask)).^p;
end

function out = mortality_rate(T,k,Tmax,rho)
    z = (Tmax-T)./rho;
    out = 1.0 - k .* exp(1.0 + z - exp(z));
end

function out = fecundity_rate(T,a_beta,b_beta,k_beta)
    z = (b_beta-T)./k_beta;
    out = a_beta .* exp(1.0 + z - exp(z));
end

function out = q_gaussian(T,Topt,sigma)
    out = exp(-((T-Topt).^2)./(2.0*sigma^2));
end

function T = daily_step_temperature(t,T_daily)
    i = floor(t)+1;
    i = max(1,min(length(T_daily),i));
    T = T_daily(i);
end

function [CS,uS] = sachet_release(t,tau,pred)
    % C_S(s): cumulative logistic release per sachet
    % u_S(s): instantaneous release rate per sachet [individuals/sachet/day]
    % Before installation, u_S = 0.

    if isempty(tau) || t < tau
        CS = 0.0;
        uS = 0.0;
        return
    end

    s = t - tau;

    A = pred.KS/pred.CS0 - 1.0;
    CS = pred.KS / (1.0 + A*exp(-pred.rS*s));
    uS = pred.rS * CS * (1.0 - CS/pred.KS);
end

function dx = state_system_integrated( ...
    t,x,T_daily,pars,fungus,pred,tau_sachet,nS)

    % Avoid small negative numerical values in rate calculations
    x = max(x,0);

    xE   = x(1);
    xL1  = x(2);
    xL2  = x(3);
    xL3  = x(4);
    xAm  = x(5);
    xAf1 = x(6);
    xAf2 = x(7);
    F    = x(8);
    P    = x(9);

    T = daily_step_temperature(t,T_daily);

    GeL = briere_rate(T,pars.a_eL,pars.p_eL);
    GL1 = briere_rate(T,pars.a_L1,pars.p_L1);
    GL2 = briere_rate(T,pars.a_L2,pars.p_L2);
    GL3 = briere_rate(T,pars.a_L3,pars.p_L3);
    GA  = briere_rate(T,pars.a_A,pars.p_A);

    M = mortality_rate( ...
        T,pars.k_mort,pars.Tmax_mort,pars.rho_mort);

    beta = fecundity_rate( ...
        T,pars.a_beta,pars.b_beta,pars.k_beta);

    % ------------------------------------------------------
    % Mortality due to B. bassiana
    % ------------------------------------------------------
    qB = q_gaussian(T,fungus.Topt,fungus.sigma);
    satF = F/(1.0 + fungus.b_B*F);

    Phi_I = fungus.kappa_I*qB*satF;
    Phi_M = fungus.kappa_M*qB*satF;
    Phi_P = fungus.kappa_P*qB*satF;

    % ------------------------------------------------------
    % Multiclass Holling type II functional response
    % ------------------------------------------------------
    Q = 1 ...
        + pred.aE *pred.hE *xE ...
        + pred.aL1*pred.hL1*xL1 ...
        + pred.aL2*pred.hL2*xL2 ...
        + pred.aL3*pred.hL3*xL3 ...
        + pred.aA *pred.hA *(xAm+xAf1+xAf2);

    DE   = pred.aE *xE  *P/Q;
    DL1  = pred.aL1*xL1 *P/Q;
    DL2  = pred.aL2*xL2 *P/Q;
    DL3  = pred.aL3*xL3 *P/Q;
    DAm  = pred.aA *xAm *P/Q;
    DAf1 = pred.aA *xAf1*P/Q;
    DAf2 = pred.aA *xAf2*P/Q;

    % ------------------------------------------------------
    % Gradual release from sachets
    % ------------------------------------------------------
    [~,uS] = sachet_release(t,tau_sachet,pred);
    input_P = pred.rhoS * nS * uS;

    dx = zeros(9,1);

    % Eggs: no direct fungal mortality in the baseline scenario
    dx(1) = beta*(xAf1 + pars.c2*xAf2) ...
            - GeL*xE - M*xE - DE;

    % Immature stages
    dx(2) = GeL*xE - GL1*xL1 - M*xL1 ...
            - Phi_I*xL1 - DL1;

    dx(3) = GL1*xL1 - GL2*xL2 - M*xL2 ...
            - Phi_I*xL2 - DL2;

    dx(4) = GL2*xL2 - GL3*xL3 - M*xL3 ...
            - Phi_I*xL3 - DL3;

    % Adults
    dx(5) = (1.0-pars.SR)*GL3*xL3 ...
            - GA*xAm - M*xAm ...
            - Phi_M*xAm - DAm;

    dx(6) = pars.SR*GL3*xL3 ...
            - xAf1 + pars.G12_back*xAf2 ...
            - Phi_M*xAf1 - DAf1;

    dx(7) = (1.0-GA-M)*xAf1 ...
            - (GA+M+pars.G12_back)*xAf2 ...
            - Phi_M*xAf2 - DAf2;

    % Fungal load
    dx(8) = -fungus.delta*F;

    % Predator: gradual input + basal loss + fungal effect
    dx(9) = input_P - (pred.muP + Phi_P)*P;
end

function result = simulate_integrated_sachets( ...
    t_eval,T_daily,pars,fungus,pred,x0, ...
    application_times,rho_B,tau_sachet,nS)

    t0 = t_eval(1);
    tf = t_eval(end);

    current_t = t0;
    current_x = x0(:);

    t_all = [];
    x_all = [];

    % Sachet installation causes NO jump in P, but is included as a
    % segmentation point so that the solver does not cross the discontinuity
    % in u_S(t-tau) within one integration segment.
    event_times = application_times(:)';

    if ~isempty(tau_sachet)
        event_times = [event_times tau_sachet];
    end

    event_times = event_times( ...
        event_times >= t0 & event_times <= tf);
    event_times = unique(sort(event_times));

    segment_ends = unique([event_times tf],'stable');

    opts = odeset( ...
        'MaxStep',1.0, ...
        'RelTol',1e-6, ...
        'AbsTol',1e-8, ...
        'NonNegative',1:9);

    for k = 1:length(segment_ends)

        t_end = segment_ends(k);

        if t_end > current_t
            mask = (t_eval >= current_t) & (t_eval <= t_end);
            t_segment = t_eval(mask);

            if isempty(t_segment) || abs(t_segment(1)-current_t) > 1e-10
                t_segment = [current_t t_segment];
            end

            if abs(t_segment(end)-t_end) > 1e-10
                t_segment = [t_segment t_end];
            end

            t_segment = unique(t_segment,'stable');

            if length(t_segment) < 2
                t_segment = [current_t t_end];
            end

            ode_fun = @(t,x) state_system_integrated( ...
                t,x,T_daily,pars,fungus,pred,tau_sachet,nS);

            [t_sol,x_sol] = ode15s( ...
                ode_fun,t_segment,current_x,opts);

            if isempty(t_all)
                t_all = t_sol;
                x_all = x_sol;
            else
                t_all = [t_all; t_sol(2:end)]; %#ok<AGROW>
                x_all = [x_all; x_sol(2:end,:)]; %#ok<AGROW>
            end

            current_t = t_end;
            current_x = x_sol(end,:)';
        end

        % --------------------------------------------------
        % Fungal impulse: the only state jump in the system
        % --------------------------------------------------
        if any(abs(t_end-application_times) < 1e-10)
            current_x(8) = current_x(8) + rho_B;
        end

        % At tau_sachet, current_x(9) is NOT modified.
        % The input to the foliage enters dx(9) through u_S(t-tau).

        % Store the post-impulse fungal state at the same time
        if ~isempty(t_all) && abs(t_all(end)-t_end) < 1e-10
            x_all(end,:) = current_x';
        end
    end

    result.t = t_all';
    result.x = x_all';
end

function A = mobile_population(x_vals)
    A = x_vals(2,:) + x_vals(3,:) + x_vals(4,:) + ...
        x_vals(5,:) + x_vals(6,:) + x_vals(7,:);
end

function m = control_metrics(t,A_base,A_ctrl)

    peak_base = max(A_base);
    peak_ctrl = max(A_ctrl);

    [~,ib] = max(A_base);
    [~,ic] = max(A_ctrl);

    tpeak_base = t(ib);
    tpeak_ctrl = t(ic);

    auc_base = trapz(t,A_base);
    auc_ctrl = trapz(t,A_ctrl);

    if peak_base > 0
        peak_reduction_pct = ...
            100*(peak_base-peak_ctrl)/peak_base;
    else
        peak_reduction_pct = NaN;
    end

    if auc_base > 0
        auc_reduction_pct = ...
            100*(auc_base-auc_ctrl)/auc_base;
    else
        auc_reduction_pct = NaN;
    end

    m.peak_base = peak_base;
    m.peak_ctrl = peak_ctrl;
    m.peak_reduction_pct = peak_reduction_pct;

    m.tpeak_base = tpeak_base;
    m.tpeak_ctrl = tpeak_ctrl;
    m.peak_delay_days = tpeak_ctrl-tpeak_base;

    m.auc_base = auc_base;
    m.auc_ctrl = auc_ctrl;
    m.auc_reduction_pct = auc_reduction_pct;
end

function pm = predator_metrics(t,P)
    pm.Pmax = max(P);
    pm.aucP = trapz(t,P);
end

function C = compatibility_auc(aucP_integrated,aucP_predator_only)
    if aucP_predator_only > 0
        C = 100 * aucP_integrated / aucP_predator_only;
    else
        C = NaN;
    end
end

function [pareto_table,best_two,Tscored] = pareto_group(T)
    % Objectives:
    %   R_AUC: maximize
    %   AUC compatibility: maximize
    %   nS: minimize

    Rauc = T.auc_reduction_med;
    Comp = T.compatibility_auc;
    Ns   = T.nS;

    n = height(T);
    isPareto = true(n,1);

    for i = 1:n
        for j = 1:n
            if i == j
                continue
            end

            no_worse = ...
                (Rauc(j) >= Rauc(i)) && ...
                (Comp(j) >= Comp(i)) && ...
                (Ns(j)   <= Ns(i));

            strictly_better = ...
                (Rauc(j) > Rauc(i)) || ...
                (Comp(j) > Comp(i)) || ...
                (Ns(j)   < Ns(i));

            if no_worse && strictly_better
                isPareto(i) = false;
                break
            end
        end
    end

    z_auc  = normalize_max(Rauc);
    z_comp = normalize_max(Comp);
    z_nS   = normalize_min(Ns);

    % Weighted distance to the ideal point (1,1,1)
    w_auc  = 0.60;
    w_comp = 0.25;
    w_nS   = 0.15;

    Dideal = sqrt( ...
        w_auc *(1-z_auc ).^2 + ...
        w_comp*(1-z_comp).^2 + ...
        w_nS  *(1-z_nS  ).^2 );

    T.isPareto = isPareto;
    T.z_auc    = z_auc;
    T.z_comp   = z_comp;
    T.z_nS     = z_nS;
    T.Dideal   = Dideal;

    Tscored = T;

    pareto_table = T(T.isPareto,:);
    pareto_table = sortrows(pareto_table,'Dideal','ascend');

    best_two = pareto_table(1:min(2,height(pareto_table)),:);
end

function z = normalize_max(x)
    xmin = min(x);
    xmax = max(x);
    if xmax > xmin
        z = (x-xmin)/(xmax-xmin);
    else
        z = ones(size(x));
    end
end

function z = normalize_min(x)
    xmin = min(x);
    xmax = max(x);
    if xmax > xmin
        z = (xmax-x)/(xmax-xmin);
    else
        z = ones(size(x));
    end
end

function plotPareto2D(T,figure_title,output_filename)

    [~,iBest] = min(T.Dideal);

    figure('Color','w','Position',[100 100 1200 380]);

    % 1) AUC reduction vs compatibility
    subplot(1,3,1)
    scatter(T.z_auc,T.z_comp,45,'filled', ...
        'DisplayName','Pareto solutions')
    hold on
    scatter(1,1,90,'d','filled', ...
        'DisplayName','Ideal point');
    scatter(T.z_auc(iBest),T.z_comp(iBest),130, ...
        'pentagram','filled', ...
        'DisplayName','Selected solution');
    xlabel('$z_{\mathrm{AUC}}$','Interpreter','latex')
    ylabel('$z_{\mathrm{comp}}$','Interpreter','latex')
    title('AUC reduction vs compatibility')
    grid on; box on; xlim([0 1.03]); ylim([0 1.03]); axis square

    % 2) AUC reduction vs sachet intensity
    subplot(1,3,2)
    scatter(T.z_auc,T.z_nS,45,'filled', ...
        'DisplayName','Pareto solutions')
    hold on
    scatter(1,1,90,'d','filled', ...
        'DisplayName','Ideal point');
    scatter(T.z_auc(iBest),T.z_nS(iBest),130, ...
        'pentagram','filled', ...
        'DisplayName','Selected solution');
    xlabel('$z_{\mathrm{AUC}}$','Interpreter','latex')
    ylabel('$z_{n_S}$','Interpreter','latex')
    title('AUC reduction vs sachet intensity')
    grid on; box on; xlim([0 1.03]); ylim([0 1.03]); axis square

    % 3) Compatibility vs sachet intensity
    subplot(1,3,3)
    scatter(T.z_comp,T.z_nS,45,'filled', ...
        'DisplayName','Pareto solutions')
    hold on
    scatter(1,1,90,'d','filled', ...
        'DisplayName','Ideal point');
    scatter(T.z_comp(iBest),T.z_nS(iBest),130, ...
        'pentagram','filled', ...
        'DisplayName','Selected solution');
    xlabel('$z_{\mathrm{comp}}$','Interpreter','latex')
    ylabel('$z_{n_S}$','Interpreter','latex')
    title('Compatibility vs sachet intensity')
    grid on; box on; xlim([0 1.03]); ylim([0 1.03]); axis square

    sgtitle(['Pareto front: ',figure_title])
    legend('Location','southwest')

    exportgraphics(gcf,[output_filename,'.png'],'Resolution',300)
end

function plotPareto3D(T,figure_title,output_filename)

    [~,iBest] = min(T.Dideal);

    figure('Color','w','Position',[100 100 760 620]);

    scatter3(T.z_auc,T.z_comp,T.z_nS,60,'filled', ...
        'DisplayName','Pareto solutions')
    hold on

    scatter3(1,1,1,120,'d','filled', ...
        'DisplayName','Ideal point');

    scatter3(T.z_auc(iBest), ...
             T.z_comp(iBest), ...
             T.z_nS(iBest), ...
             160,'pentagram','filled', ...
             'DisplayName','Selected solution');

    xlabel('$z_{\mathrm{AUC}}$','Interpreter','latex')
    ylabel('$z_{\mathrm{comp}}$','Interpreter','latex')
    zlabel('$z_{n_S}$','Interpreter','latex')

    title(['Pareto front: ',figure_title])

    xlim([0 1.03]); ylim([0 1.03]); zlim([0 1.03])
    xticks(0:0.2:1); yticks(0:0.2:1); zticks(0:0.2:1)

    grid on; box on; axis square
    view(40,25)
    legend('Location','best')

    exportgraphics(gcf,[output_filename,'.png'],'Resolution',300)
end
