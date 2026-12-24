%% =========================================================
% LOGISTIC RELEASE MODEL FOR Neoseiulus californicus
%
% Experimental data: Shimoda et al. (2019), Fig. 2a.
% Logistic formulation: Solano-Rojas et al. (2022).
%
% The observed values were approximately digitized from
% Fig. 2a of Shimoda et al. (2019).
%
% K_S is fixed. C_S0 and r_S are estimated using
% nonlinear least squares (lsqcurvefit).
% ==========================================================

clear; clc; close all;
week = (0:8)';
t = 7*week;                     % Time in days

Cobs = [0; 94; 436; 1859; 2025; 2038; 2041; 2041; 2041];

%% Logistic release model

KS = 2040.9;                    % Individuals per sachet

% p(1): Initial cumulative release (C_S0)
% p(2): Logistic growth rate (r_S)

model = @(p,t) KS ./ ...
    (1 + (KS./p(1) - 1).*exp(-p(2).*t));

p0 = [0.4, 0.5];                % Initial parameter values

lb = [1e-6, 1e-6];              % Lower bounds
ub = [KS, 5];                   % Upper bounds

opts = optimoptions('lsqcurvefit','Display','off');

pest = lsqcurvefit(model,p0,t,Cobs,lb,ub,opts);

CS0 = pest(1);
rS  = pest(2);

%% Goodness of fit

Cfit = model(pest,t);

SSres = sum((Cobs-Cfit).^2);
SStot = sum((Cobs-mean(Cobs)).^2);

R2 = 1 - SSres/SStot;

% Time required to reach half of the asymptotic release

t50 = log(KS/CS0 - 1)/rS;

%% Estimated parameters

fprintf('\n=========================================\n');
fprintf('LOGISTIC RELEASE MODEL\n');
fprintf('=========================================\n');

fprintf('K_S   = %.4f individuals/sachet (fixed)\n',KS);
fprintf('C_S0  = %.6f individuals/sachet\n',CS0);
fprintf('r_S   = %.6f d^-1\n',rS);
fprintf('R^2   = %.6f\n',R2);
fprintf('t_50  = %.3f days\n',t50);

%% Logistic release curve

tt = linspace(0,56,500);
Ccurve = model(pest,tt);

figure('Color','w','Position',[100 100 850 600]);

% Digitized experimental data

scatter(t,Cobs,70,'filled', ...
    'DisplayName','Digitized data from Shimoda et al. (2019)');
hold on;

% Fitted logistic curve

plot(tt,Ccurve,'LineWidth',2.5, ...
    'DisplayName','Nonlinear least-squares fit');

% Asymptotic cumulative release

yline(KS,'--','K_S = 2040.9', ...
    'LineWidth',1.2, ...
    'HandleVisibility','off');

xlabel('Time since sachet installation (days)');
ylabel('Cumulative release (individuals/sachet)');

title('Logistic fit to the data of Shimoda et al. (2019)');

legend('Location','southeast');

grid on;
box on;

% Estimated parameters and goodness of fit

txt = sprintf(['C_{S,0} = %.4f individuals/sachet\n' ...
               'r_S = %.4f d^{-1}\n' ...
               'R^2 = %.4f\n' ...
               't_{50} = %.2f days'], ...
               CS0,rS,R2,t50);

text(0.04,0.73,txt, ...
    'Units','normalized', ...
    'FontSize',11, ...
    'BackgroundColor','w', ...
    'EdgeColor',[0.5 0.5 0.5]);

exportgraphics(gcf,'logistic_fit_Shimoda.pdf', ...
    'ContentType','vector');

fprintf('\nFigure saved as: logistic_fit_Shimoda.pdf\n');