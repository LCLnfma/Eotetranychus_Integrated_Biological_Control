%% Sensitivity of Pareto strategy selection to objective weights
% Uses the existing Pareto CSV files. No ODE simulations.
% Order of weights: AUC reduction, compatibility, release effort.
clear; clc; close all;

files = {'pareto_early_sachets_1.csv', ...
         'pareto_late_sachets_1.csv'};
% If necessary, change only the two filenames above.

groups = {'Early','Late'};
wref = [0.60 0.25 0.15; 1/3 1/3 1/3; 0.40 0.45 0.15];
refNames = {'A','B','C'};
markers = {'o','s','^'};

%% Positive simplex grid (step = 0.01)
N = 100;
[I,J] = ndgrid(1:N-2,1:N-2);
K = N-I-J;
valid = K >= 1;
W = [I(valid),J(valid),K(valid)]/N;
assert(size(W,1)==4851);
assert(all(abs(sum(W,2)-1)<1e-12));

% Ternary coordinates: AUC at top, compatibility at left, effort at right.
h = sqrt(3)/2;
X = W(:,3) + W(:,1)/2;
Y = h*W(:,1);
Xref = wref(:,3) + wref(:,1)/2;
Yref = h*wref(:,1);

T = cell(2,1);
selected = cell(2,1);

%% Rank strategies using original normalization from each CSV
for g = 1:2
    T{g} = readtable(files{g});
    Z = [T{g}.z_auc,T{g}.z_comp,T{g}.z_nS];
    assert(all(isfinite(Z(:))), 'Invalid normalized objectives.');
    C = (1-Z).^2;

    % Squared weighted distance; same minimizer as Dideal.
    D2 = W*C.';
    [d2min,idx] = min(D2,[],2);
    ties = sum(abs(D2-d2min)<=1e-12,2)>1;
    fprintf('\n%s: %d Pareto strategies; %d grid points; %d ties\n', ...
        groups{g},height(T{g}),size(W,1),nnz(ties));

    % In case of ties, min chooses the first row in the source CSV.
    selected{g} = T{g}(idx,:);
    S = selected{g};
    counts = accumarray(idx,1,[height(T{g}),1]);
    F = T{g}(:,{'regimen','Delta','nS','auc_reduction_med','compatibility_auc'});
    F.count = counts;
    F.frequency_pct = 100*counts/size(W,1);
    F = sortrows(F,'frequency_pct','descend');
    disp(F(F.count>0,:));
    writetable(F,['simplex_frequency_' lower(groups{g}) '.csv']);

    fprintf('Delta = 10 or 12 d: %.2f %%\n', ...
        100*mean(ismember(S.Delta,[10 12])));
    for d = 0:2:12
        fprintf('Delta = %2d d: %6.2f %%\n',d,100*mean(S.Delta==d));
    end
    for n = [1 3 6]
        fprintf('nS = %d: %.2f %%\n',n,100*mean(S.nS==n));
    end

    for k = 1:size(wref,1)
        [ds,order] = sort(sqrt(C*wref(k,:).'));
        R = T{g}(order(1:2), ...
            {'regimen','Delta','nS','auc_reduction_med','compatibility_auc'});
        R.Dideal = ds(1:2);
        fprintf('Reference %s: [%g %g %g]\n',refNames{k},wref(k,:));
        disp(R);
    end

    G = table(W(:,1),W(:,2),W(:,3),string(S.regimen),S.Delta,S.nS, ...
        sqrt(d2min),'VariableNames',{'w_auc','w_comp','w_nS','regimen', ...
        'Delta','nS','Dideal'});
    writetable(G,['simplex_grid_' lower(groups{g}) '.csv']);
end

%% Ternary maps: color by delay and release intensity
deltaColors = [0.282 0.086 0.407; 0.247 0.278 0.537; ...
               0.180 0.431 0.557; 0.128 0.567 0.551; ...
               0.165 0.700 0.501; 0.404 0.800 0.357; ...
               0.790 0.878 0.110];
nsColors = [0.267 0.467 0.667; 0.133 0.533 0.200; 0.800 0.400 0.467];

fig = figure('Color','w','Position',[100 60 1100 930]);
tl = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
for r = 1:2
    for g = 1:2
        ax = nexttile(tl);
        hold(ax,'on');
        if r==1
            vals = 0:2:12;
            colors = deltaColors;
            v = selected{g}.Delta;
            legendTitle = '\Delta (d)';
        else
            vals = [1 3 6];
            colors = nsColors;
            v = selected{g}.nS;
            legendTitle = 'Sachets per tree';
        end
        hh = gobjects(numel(vals),1);
        for j = 1:numel(vals)
            take = v==vals(j);
            scatter(ax,X(take),Y(take),20,colors(j,:),'filled', ...
                'MarkerEdgeColor','none','HandleVisibility','off');
            hh(j) = plot(ax,NaN,NaN,'o','MarkerFaceColor',colors(j,:), ...
                'MarkerEdgeColor','none','MarkerSize',6,'LineStyle','none');
        end
        plot(ax,[0 .5 1 0],[0 h 0 0],'k-','LineWidth',0.9, ...
            'HandleVisibility','off');
        for k = 1:3
            plot(ax,Xref(k),Yref(k),markers{k},'MarkerSize',7, ...
                'MarkerFaceColor','w','MarkerEdgeColor','k', ...
                'LineWidth',1.1,'HandleVisibility','off');
            text(ax,Xref(k)+0.024,Yref(k)+0.018,refNames{k}, ...
                'FontWeight','bold','FontSize',9);
        end
        % Vertex labels: objective name and mathematical symbol.
        text(ax,.5,h+.025,'AUC reduction ($R_{\mathrm{AUC}}$)', ...
            'Interpreter','latex','FontSize',11, ...
            'HorizontalAlignment','center','VerticalAlignment','bottom');
        text(ax,0,-.035,'Compatibility ($C_P^{\mathrm{AUC}}$)', ...
            'Interpreter','latex','FontSize',11, ...
            'HorizontalAlignment','left','VerticalAlignment','top');
        text(ax,1,-.035,'Sachets per tree ($n_S$)', ...
            'Interpreter','latex','FontSize',11, ...
            'HorizontalAlignment','right','VerticalAlignment','top');
        axis(ax,'equal'); xlim(ax,[-.08 1.08]); ylim(ax,[-.12 h+.11]);
        axis(ax,'off');
        title(ax,sprintf('(%c) %s intervention','a'+(r-1)*2+g-1,groups{g}));
        if g==2
            lg = legend(ax,hh,compose('%g',vals),'Location','eastoutside');
            title(lg,legendTitle);
            lg.Box = 'off';
        end
    end
end
sgtitle(tl,{'Weight sensitivity of Pareto strategy selection', ...
    'A: (0.60, 0.25, 0.15)   B: (1/3, 1/3, 1/3)   C: (0.40, 0.45, 0.15)'});
exportgraphics(fig,'pareto_simplex_matlab_labels.pdf','Resolution',350);

