%% PRCC_global_control_sobres.m
% Sensibilidad global LHS + PRCC del modelo final con sobres.
% La plaga se fija en la mediana posterior.
% Parámetros (17): rho_B, delta_F, kappa_M, kappa_I, kappa_P, rho_S, mu_P,
% aE, hE, aL1, hL1, aL2, hL2, aL3, hL3, aA, hA.
% Respuestas: R_AUC, Pmax, AUC_P, C_P^AUC.

clear; clc; close all;

%% Dates
base_dir = '/Users/lauracruzadolima/Documents/POSDOC/Registros de conteos/fit_Parameters/Control_1';
file_counts = fullfile(base_dir,'E_kankitus.csv');
file_temp   = fullfile(base_dir,'temperatura_tepe.csv');
file_post   = fullfile(base_dir,'posterior_Global_with_p.csv');

DT = 0.5;
fecha_inicio = datetime(2024,4,1);

FILE_COUNTS = readtable(file_counts);
FILE_TEMP   = readtable(file_temp);
post        = readtable(file_post);

[t_days,T_daily,y_obs,t_obs_days] = prepare_data(FILE_COUNTS,FILE_TEMP);
t_eval = t_days(1):DT:t_days(end);

%% Posterior
pars = posterior_parameters_median(post);

%% Parameters B. bassiana
fungus0.b_B     = 2.0e-4;   % fijo en este PRCC
fungus0.delta   = 0.08;
fungus0.Topt    = 27.5;     % fijo
fungus0.sigma   = 5.0;      % fijo
fungus0.kappa_M = 6.0e-5;
fungus0.kappa_I = 4.68e-5;
fungus0.kappa_P = 5.0e-5;
rhoB0 = 5000;

%% Parameters californicus
pred0.muP  = 0.028;
pred0.KS   = 2040.9;   % fijo
% pred0.CS0  = 0.37;     % fijo
% pred0.rS   = 0.526;    % fijo
pred0.CS0 = 0.458186;
pred0.rS  = 0.508528;
pred0.rhoS = 2.0e-5;

pred0.AH = 22.1830809;
pred0.Ae_imm = pi*(3.5/2)^2;

a_lit_h = [0.184 0.119 0.148 0.033];
h_lit_h = [1.907 0.537 1.127 0.714];

a_imm = 24.*a_lit_h.*(pred0.Ae_imm/pred0.AH);
h_imm = h_lit_h./24;

pred0.aE  = a_imm(1); pred0.hE  = h_imm(1);
pred0.aL1 = a_imm(2); pred0.hL1 = h_imm(2);
pred0.aL2 = a_imm(3); pred0.hL2 = h_imm(3);
pred0.aL3 = a_imm(4); pred0.hL3 = h_imm(4);

pred0.Ae_A = 6.25;
pred0.aA   = 24*0.01*(pred0.Ae_A/pred0.AH);
pred0.hA   = mean([4.42 4.47])/24;

%% Parameters PRCC
% Se varian 17 parametros del modulo de control biologico.
paramNames = {'rho_B','delta_F','kappa_M','kappa_I','kappa_P','rho_S','mu_P', ...
              'aE','hE','aL1','hL1','aL2','hL2','aL3','hL3','aA','hA'};

paramLabels = {'\rho_B','\delta_F','\kappa_M','\kappa_I','\kappa_P','\rho_S','\mu_P', ...
               'a_E','h_E','a_{L1}','h_{L1}','a_{L2}','h_{L2}', ...
               'a_{L3}','h_{L3}','a_A','h_A'};

baseValues = [rhoB0, fungus0.delta, fungus0.kappa_M, fungus0.kappa_I, ...
              fungus0.kappa_P, pred0.rhoS, pred0.muP, ...
              pred0.aE, pred0.hE, pred0.aL1, pred0.hL1, ...
              pred0.aL2, pred0.hL2, pred0.aL3, pred0.hL3, ...
              pred0.aA, pred0.hA];

scale_a_imm = 24*(pred0.Ae_imm/pred0.AH);

bounds = [ ...
    1.70e3,                         1.00e4; ...   % rho_B
    0.03,                           0.14;    ...   % delta_F
    5.25e-5,                        6.48e-5; ...   % kappa_M
    3.94e-5,                        5.31e-5; ...   % kappa_I
    0.75*fungus0.kappa_P,           1.25*fungus0.kappa_P; ... % kappa_P
    0.75*pred0.rhoS,                1.25*pred0.rhoS; ...      % rho_S
    0.023,                          0.044;   ...   % mu_P
    0.0,                            0.407*scale_a_imm; ...     % aE
    1.600/24,                       2.214/24; ...               % hE
    0.060*scale_a_imm,              0.179*scale_a_imm; ...     % aL1
    0.394/24,                       0.681/24; ...               % hL1
    0.081*scale_a_imm,              0.216*scale_a_imm; ...     % aL2
    0.949/24,                       1.305/24; ...               % hL2
    0.024*scale_a_imm,              0.043*scale_a_imm; ...     % aL3
    0.345/24,                       1.083/24; ...               % hL3
    0.75*pred0.aA,                  1.25*pred0.aA; ...         % aA
    4.42/24,                        4.47/24];                   % hA

range_table = table(string(paramNames(:)),baseValues(:),bounds(:,1),bounds(:,2), ...
    'VariableNames',{'parameter','baseline','lower','upper'});
writetable(range_table,'PRCC_rangos_parametros.csv');
disp(range_table);

%% LHS
N_LHS = 1000;   
rng(1);

kpar = numel(paramNames);
U = lhsdesign(N_LHS,kpar,'criterion','maximin','iterations',50);
X = zeros(N_LHS,kpar);

for j = 1:kpar
    X(:,j) = bounds(j,1) + U(:,j).*(bounds(j,2)-bounds(j,1));
end

%% Representative scenarios
idx_early = find(y_obs>0,1,'first');
if isempty(idx_early)
    error('No se encontro una observacion positiva para definir el inicio temprano.');
end
t_early = t_obs_days(idx_early);

late_start_date = datetime(2024,6,1);
t_late = days(late_start_date-fecha_inicio);

scenarios(1).name = 'early';
scenarios(1).label = 'Early_7d, \Delta=10, n_{S}=6';
scenarios(1).app_times = [t_early t_early+7];
scenarios(1).Delta = 10;
scenarios(1).nS = 6;

scenarios(2).name = 'late';
scenarios(2).label = 'Late_5d, \Delta=10, n_{S}=6';
scenarios(2).app_times = [t_late t_late+5];
scenarios(2).Delta = 10;
scenarios(2).nS = 6;

for s = 1:numel(scenarios)
    scenarios(s).tau = scenarios(s).app_times(end)+scenarios(s).Delta;
end

%% Initial condition and uncontrolled reference
x0 = [20;0;0;0;0;10;0;0;0];

result_base = simulate_integrated_sachets( ...
    t_eval,T_daily,pars,fungus0,pred0,x0,[],0.0,[],0);

A_base = interp1(result_base.t,mobile_population(result_base.x), ...
                 t_eval,'linear','extrap');
AUC_base = trapz(t_eval,A_base);

%% PRCC by scenario
responseNames  = {'R_AUC','Pmax','AUC_P','C_P_AUC'};
responseLabels = {'a) R_{AUC}','b) P_{max}','c) AUC_P','d) C_P^{AUC}'};

for ss = 1:numel(scenarios)

    sc = scenarios(ss);
    Y = nan(N_LHS,4);

    fprintf('\n=============================================\n');
    fprintf('PRCC: %s\n',sc.label);
    fprintf('=============================================\n');

    for i = 1:N_LHS

        rho_B_i = X(i,1);

        fungus_i = fungus0;
        fungus_i.delta   = X(i,2);
        fungus_i.kappa_M = X(i,3);
        fungus_i.kappa_I = X(i,4);
        fungus_i.kappa_P = X(i,5);

        pred_i = pred0;
        pred_i.rhoS = X(i,6);
        pred_i.muP  = X(i,7);

        pred_i.aE  = X(i,8);
        pred_i.hE  = X(i,9);
        pred_i.aL1 = X(i,10);
        pred_i.hL1 = X(i,11);
        pred_i.aL2 = X(i,12);
        pred_i.hL2 = X(i,13);
        pred_i.aL3 = X(i,14);
        pred_i.hL3 = X(i,15);
        pred_i.aA  = X(i,16);
        pred_i.hA  = X(i,17);

       
        result_int = simulate_integrated_sachets( ...
            t_eval,T_daily,pars,fungus_i,pred_i,x0, ...
            sc.app_times,rho_B_i,sc.tau,sc.nS);

        A_int = interp1(result_int.t,mobile_population(result_int.x), ...
                        t_eval,'linear','extrap');
        P_int = interp1(result_int.t,result_int.x(9,:), ...
                        t_eval,'linear','extrap');

        AUC_int = trapz(t_eval,A_int);
        R_AUC = 100*(1-AUC_int/AUC_base);

        Pmax = max(P_int);
        AUC_P_int = trapz(t_eval,P_int);

        % Depredador solo, mismos parametros del depredador, nS y tau
        result_solo = simulate_integrated_sachets( ...
            t_eval,T_daily,pars,fungus_i,pred_i,x0, ...
            [],0.0,sc.tau,sc.nS);

        P_solo = interp1(result_solo.t,result_solo.x(9,:), ...
                         t_eval,'linear','extrap');
        AUC_P_solo = trapz(t_eval,P_solo);

        C_P_AUC = 100*AUC_P_int/AUC_P_solo;

        Y(i,:) = [R_AUC Pmax AUC_P_int C_P_AUC];

        if mod(i,100)==0 || i==N_LHS
            fprintf('  %d / %d\n',i,N_LHS);
        end
    end

    [PRCC,PVAL] = compute_prcc(X,Y);

    Tout = table(string(paramNames(:)), ...
        PRCC(:,1),PVAL(:,1),PRCC(:,2),PVAL(:,2), ...
        PRCC(:,3),PVAL(:,3),PRCC(:,4),PVAL(:,4), ...
        'VariableNames',{'parameter', ...
        'PRCC_R_AUC','p_R_AUC', ...
        'PRCC_Pmax','p_Pmax', ...
        'PRCC_AUC_P','p_AUC_P', ...
        'PRCC_C_P_AUC','p_C_P_AUC'});

    disp(Tout);
    writetable(Tout,sprintf('PRCC_%s.csv',sc.name));

    Tsamples = [array2table(X,'VariableNames',paramNames), ...
                array2table(Y,'VariableNames',responseNames)];
    writetable(Tsamples,sprintf('PRCC_muestras_%s.csv',sc.name));

    figure('Color','w','Position',[60 80 1500 850]);

    for rr = 1:4
        subplot(2,2,rr);
        bar(PRCC(:,rr),'FaceColor',[0.20 0.60 0.25],'EdgeColor','none');
        hold on;
        yline(0,'k-');
        ylim([-1 1]);
        grid on; box on;

        xticks(1:kpar);
        xticklabels(paramLabels);
        set(gca,'TickLabelInterpreter','tex','FontSize',9);
        xtickangle(45);

        ylabel('PRCC');
        title(responseLabels{rr},'Interpreter','tex');

        for jj = 1:kpar
            if PVAL(jj,rr)<0.05
                val = PRCC(jj,rr);
                if val>=0
                    ypos = min(val+0.06,0.96);
                else
                    ypos = max(val-0.10,-0.96);
                end
                text(jj,ypos,'*','HorizontalAlignment','center','FontSize',13);
            end
        end
    end

    sgtitle(['PRCC - ' sc.label]);
    exportgraphics(gcf,sprintf('PRCC_%s.pdf',sc.name),'Resolution',300);
end

fprintf('\nPRCC finalizado.\n');

%% =========================================================
% FUNCTIONS
% =========================================================

function [t_days,T_daily,y_obs,t_obs_days] = prepare_data(df_counts,df_temp)

    df_counts.Fechas = dateshift(datetime(df_counts.Fechas),'start','day');
    df_temp.Fecha    = dateshift(datetime(df_temp.Fecha),'start','day');

    [~,ia] = unique(df_counts.Fechas,'last');
    df_counts = sortrows(df_counts(ia,:),'Fechas');

    [~,ib] = unique(df_temp.Fecha,'last');
    df_temp = sortrows(df_temp(ib,:),'Fecha');

    df_counts = renamevars(df_counts,'Fechas','Fecha');

    df = outerjoin(df_temp(:,{'Fecha','Temperatura'}), ...
                   df_counts(:,{'Fecha','Promedio'}), ...
                   'Keys','Fecha','MergeKeys',true,'Type','left');

    df = sortrows(df,'Fecha');

    t_days = days(df.Fecha-df.Fecha(1));
    T_daily = df.Temperatura;

    obs_mask = ~isnan(df.Promedio);
    y_obs = df.Promedio(obs_mask);
    t_obs_days = days(df.Fecha(obs_mask)-df.Fecha(1));
end

function pars = posterior_parameters_median(post)

    pars.a_eL = 0.000309651; pars.p_eL = 0.283549;
    pars.a_L1 = 0.000591476; pars.p_L1 = 0.202752;
    pars.a_L2 = 0.000666829; pars.p_L2 = 0.235524;
    pars.a_L3 = 0.000373163; pars.p_L3 = 0.436374;
    pars.a_A  = 0.000108623; pars.p_A  = 0.300295;

    pars.k_mort    = 0.931427;
    pars.Tmax_mort = 23.264781;
    pars.rho_mort  = 11.843984;

    pars.a_beta   = median(post.a_beta,'omitnan');
    pars.b_beta   = median(post.b_beta,'omitnan');
    pars.k_beta   = median(post.k_beta,'omitnan');
    pars.c2       = median(post.c2,'omitnan');
    pars.G12_back = median(post.a2,'omitnan');

    pars.SR = 0.76;
end

function out = briere_rate(T,a,p,Tm,TM)
    if nargin<4, Tm=10.8; end
    if nargin<5, TM=35.0; end

    out = zeros(size(T));
    mask = (T>Tm) & (T<TM);
    out(mask) = a.*T(mask).*(T(mask)-Tm).*(TM-T(mask)).^p;
end

function out = mortality_rate(T,k,Tmax,rho)
    z = (Tmax-T)./rho;
    out = 1-k.*exp(1+z-exp(z));
end

function out = fecundity_rate(T,a_beta,b_beta,k_beta)
    z = (b_beta-T)./k_beta;
    out = a_beta.*exp(1+z-exp(z));
end

function out = q_gaussian(T,Topt,sigma)
    out = exp(-((T-Topt).^2)./(2*sigma^2));
end

function T = daily_step_temperature(t,T_daily)
    ii = floor(t)+1;
    ii = max(1,min(length(T_daily),ii));
    T = T_daily(ii);
end

function [CS,uS] = sachet_release(t,tau,pred)

    if isempty(tau) || t<tau
        CS=0; uS=0; return
    end

    s = t-tau;
    AA = pred.KS/pred.CS0-1;

    CS = pred.KS/(1+AA*exp(-pred.rS*s));
    uS = pred.rS*CS*(1-CS/pred.KS);
end

function dx = state_system_integrated(t,x,T_daily,pars,fungus,pred,tau_sachet,nS)

    x = max(x,0);

    xE=x(1); xL1=x(2); xL2=x(3); xL3=x(4);
    xAm=x(5); xAf1=x(6); xAf2=x(7); F=x(8); P=x(9);

    T = daily_step_temperature(t,T_daily);

    GeL = briere_rate(T,pars.a_eL,pars.p_eL);
    GL1 = briere_rate(T,pars.a_L1,pars.p_L1);
    GL2 = briere_rate(T,pars.a_L2,pars.p_L2);
    GL3 = briere_rate(T,pars.a_L3,pars.p_L3);
    GA  = briere_rate(T,pars.a_A,pars.p_A);

    M = mortality_rate(T,pars.k_mort,pars.Tmax_mort,pars.rho_mort);
    beta = fecundity_rate(T,pars.a_beta,pars.b_beta,pars.k_beta);

    qB = q_gaussian(T,fungus.Topt,fungus.sigma);
    satF = F/(1+fungus.b_B*F);

    Phi_I = fungus.kappa_I*qB*satF;
    Phi_M = fungus.kappa_M*qB*satF;
    Phi_P = fungus.kappa_P*qB*satF;

    Q = 1 ...
        + pred.aE*pred.hE*xE ...
        + pred.aL1*pred.hL1*xL1 ...
        + pred.aL2*pred.hL2*xL2 ...
        + pred.aL3*pred.hL3*xL3 ...
        + pred.aA*pred.hA*(xAm+xAf1+xAf2);

    DE   = pred.aE*xE*P/Q;
    DL1  = pred.aL1*xL1*P/Q;
    DL2  = pred.aL2*xL2*P/Q;
    DL3  = pred.aL3*xL3*P/Q;
    DAm  = pred.aA*xAm*P/Q;
    DAf1 = pred.aA*xAf1*P/Q;
    DAf2 = pred.aA*xAf2*P/Q;

    [~,uS] = sachet_release(t,tau_sachet,pred);
    input_P = pred.rhoS*nS*uS;

    dx = zeros(9,1);

    dx(1) = beta*(xAf1+pars.c2*xAf2)-GeL*xE-M*xE-DE;
    dx(2) = GeL*xE-GL1*xL1-M*xL1-Phi_I*xL1-DL1;
    dx(3) = GL1*xL1-GL2*xL2-M*xL2-Phi_I*xL2-DL2;
    dx(4) = GL2*xL2-GL3*xL3-M*xL3-Phi_I*xL3-DL3;

    dx(5) = (1-pars.SR)*GL3*xL3-GA*xAm-M*xAm-Phi_M*xAm-DAm;

    dx(6) = pars.SR*GL3*xL3-xAf1+pars.G12_back*xAf2 ...
            -Phi_M*xAf1-DAf1;

    dx(7) = (1-GA-M)*xAf1-(GA+M+pars.G12_back)*xAf2 ...
            -Phi_M*xAf2-DAf2;

    dx(8) = -fungus.delta*F;
    dx(9) = input_P-(pred.muP+Phi_P)*P;
end

function result = simulate_integrated_sachets( ...
    t_eval,T_daily,pars,fungus,pred,x0,application_times,rho_B,tau_sachet,nS)

    t0=t_eval(1); tf=t_eval(end);
    current_t=t0; current_x=x0(:);

    t_all=[]; x_all=[];

    event_times = application_times(:)';
    if ~isempty(tau_sachet)
        event_times = [event_times tau_sachet];
    end

    event_times = event_times(event_times>=t0 & event_times<=tf);
    event_times = unique(sort(event_times));
    segment_ends = unique([event_times tf],'stable');

    opts = odeset('MaxStep',1.0,'RelTol',1e-6,'AbsTol',1e-8,'NonNegative',1:9);

    for kk=1:length(segment_ends)

        t_end=segment_ends(kk);

        if t_end>current_t

            mask=(t_eval>=current_t)&(t_eval<=t_end);
            t_segment=t_eval(mask);

            if isempty(t_segment) || abs(t_segment(1)-current_t)>1e-10
                t_segment=[current_t t_segment];
            end

            if abs(t_segment(end)-t_end)>1e-10
                t_segment=[t_segment t_end];
            end

            t_segment=unique(t_segment,'stable');

            ode_fun=@(t,x) state_system_integrated( ...
                t,x,T_daily,pars,fungus,pred,tau_sachet,nS);

            [t_sol,x_sol]=ode15s(ode_fun,t_segment,current_x,opts);

            if isempty(t_all)
                t_all=t_sol; x_all=x_sol;
            else
                t_all=[t_all; t_sol(2:end)]; 
                x_all=[x_all; x_sol(2:end,:)]; 
            end

            current_t=t_end;
            current_x=x_sol(end,:)';
        end

        if any(abs(t_end-application_times)<1e-10)
            current_x(8)=current_x(8)+rho_B;
        end

        if ~isempty(t_all) && abs(t_all(end)-t_end)<1e-10
            x_all(end,:)=current_x';
        end
    end

    result.t=t_all';
    result.x=x_all';
end

function A = mobile_population(x_vals)
    A=x_vals(2,:)+x_vals(3,:)+x_vals(4,:)+ ...
      x_vals(5,:)+x_vals(6,:)+x_vals(7,:);
end

function [PRCC,PVAL] = compute_prcc(X,Y)
% PRCC = correlacion de residuos despues de transformar todas
% las variables a rangos.

    [n,k]=size(X);
    m=size(Y,2);

    RX=zeros(size(X));
    RY=zeros(size(Y));

    for j=1:k
        RX(:,j)=tiedrank(X(:,j));
    end

    for q=1:m
        RY(:,q)=tiedrank(Y(:,q));
    end

    PRCC=nan(k,m);
    PVAL=nan(k,m);

    for j=1:k

        others=setdiff(1:k,j);
        Z=[ones(n,1) RX(:,others)];

        bx=Z\RX(:,j);
        rx=RX(:,j)-Z*bx;

        for q=1:m

            valid=isfinite(rx)&isfinite(RY(:,q));

            Zq=Z(valid,:);
            yq=RY(valid,q);

            by=Zq\yq;
            ry=yq-Zq*by;
            rxq=rx(valid);

            R=corrcoef(rxq,ry);
            r=R(1,2);

            PRCC(j,q)=r;

            nv=sum(valid);
            df=nv-k-1;

            if isfinite(r) && abs(r)<1 && df>0
                tstat=r*sqrt(df/(1-r^2));
                PVAL(j,q)=2*tcdf(-abs(tstat),df);
            elseif abs(r)==1
                PVAL(j,q)=0;
            end
        end
    end
end
