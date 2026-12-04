function stem = pba_figure()
%PBA_FIGURE  Acceptance figure of the pilus thermal-fluctuation scheme (v9.0.0)
%
%  Reads output/test_pb/pba_analysis.mat (pba_analyse) and writes
%  output/test_pb/fig_pili_thermal_acceptance.{png,pdf} at print size
%  (183 mm wide, Arial, Okabe-Ito colours).  This is a MATLAB preview; the
%  paper version of Fig. 8 is drawn by post_processing/plot_nature_figures.py.
%
%  a-c  mode energy <a^2>/kT of the thermal bending orders against time,
%       runs started from rest: simulation with pilus noise (solid),
%       body-only noise (dotted), linear theory of each scheme (dashed).
%  d-f  body-frame rotational diffusivity MSD/(2 lag) against lag time:
%       simulation (markers, s.e.m.) and linear theory (lines).
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-11-11

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
L = load(fullfile(root, 'output', 'test_pb', 'pba_analysis.mat'));  R = L.R;
c1 = [0.000 0.447 0.698];  c2 = [0.835 0.369 0.000];  cg = [0.55 0.55 0.55];  cp = [0.800 0.475 0.655];
tau = char(964);  perp = char(8869);  par = char(8741);

fig = figure('Units', 'centimeters', 'Position', [2 2 18.3 11.0], 'Color', 'w', 'Visible', 'off', ...
    'PaperUnits', 'centimeters', 'PaperSize', [18.3 11.0], 'PaperPosition', [0 0 18.3 11.0]);
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% ---- a-c: mode energies
top = {'D1', 'D1c', 'a', '1 filament, 293 K'; 'C1', '', 'b', '1 filament, 2.93 K'; 'D4', 'D4c', 'c', '4 filaments, 293 K'};
for p = 1:3
    ax = nexttile(tl); hold(ax, 'on');
    if ~isfield(R, top{p, 1}), axis(ax, 'off'); continue; end
    A = R.(top{p, 1});  t = A.grow.t;
    plot(ax, [0 t(end)], [1 1], '-', 'Color', cg, 'LineWidth', 0.5);
    h = gobjects(0);  names = {};
    cols = {c1, c2};
    for o = 1:2
        h(end+1) = plot(ax, t, A.grow.sim(o, :), '-', 'Color', cols{o}, 'LineWidth', 0.75); %#ok<AGROW>
        names{end+1} = sprintf('order %d, pilus noise', o); %#ok<AGROW>
    end
    for o = 1:2
        hth = plot(ax, t, A.grow.theory(o, :), '--', 'Color', 'k', 'LineWidth', 0.75);
    end
    if ~isempty(top{p, 2}) && isfield(R, top{p, 2})
        B = R.(top{p, 2});
        for o = 1:2
            h(end+1) = plot(ax, B.grow.t, B.grow.sim(o, :), ':', 'Color', cols{o}, 'LineWidth', 0.9); %#ok<AGROW>
            names{end+1} = sprintf('order %d, body-only noise', o); %#ok<AGROW>
            plot(ax, B.grow.t, B.grow.theory(o, :), '--', 'Color', 'k', 'LineWidth', 0.75);
        end
    end
    h(end+1) = hth;  names{end+1} = 'linear theory'; %#ok<AGROW>
    set(ax, 'XLim', [0 t(end)], 'YLim', [0 1.6]);
    style(ax);
    xlabel(ax, '{\itt} (s)', 'FontName', 'Arial', 'FontSize', 7.5, 'Interpreter', 'tex');
    ylabel(ax, '\langle{\ita}^2\rangle / {\itk}_B{\itT}', 'FontName', 'Arial', 'FontSize', 7.5, 'Interpreter', 'tex');
    text(ax, 0.97, 0.97, top{p, 4}, 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
        'FontName', 'Arial', 'FontSize', 6.5);
    ax.UserData = top{p, 3};
    if p == 1
        lg = legend(ax, h, names, 'Box', 'off', 'FontName', 'Arial', 'FontSize', 6, 'NumColumns', 5, 'TextColor', 'k');
        lg.ItemTokenSize = [14 8];  lg.Layout.Tile = 'north';
    end
end

% ---- d-f: rotational diffusivity against lag
%  rows of D_sim / D_th: 1-3 translation, 4-6 rotation (body frame, axis 1 = long axis)
bot = {'D1', 'D1c', 'd', [5 6], ['{\itD}_{r' perp '} (rad^2 s^{-1})'], '1 filament'; ...
       'D4', 'D4c', 'e', [5 6], ['{\itD}_{r' perp '} (rad^2 s^{-1})'], '4 filaments'; ...
       'D4', 'D4c', 'f', 4,     ['{\itD}_{r' par '} (rad^2 s^{-1})'],  '4 filaments'};
for p = 1:3
    ax = nexttile(tl); hold(ax, 'on');
    if ~isfield(R, bot{p, 1}), axis(ax, 'off'); continue; end
    A = R.(bot{p, 1});  ic = bot{p, 4};  lag = A.lags_s;
    plot(ax, [1e-3 0.4], mean(A.D_rigid(ic)) * [1 1], '-', 'Color', cg, 'LineWidth', 0.5);
    plot(ax, [1e-3 0.4], mean(A.D_flex(ic)) * [1 1], '-', 'Color', cg, 'LineWidth', 0.5);
    h = gobjects(0);  names = {};
    sets = {A, c1, 'o', 'pilus noise'};
    if isfield(R, bot{p, 2}), sets(2, :) = {R.(bot{p, 2}), cp, 's', 'body-only noise'}; end
    for q = 1:size(sets, 1)
        S = sets{q, 1};
        y = mean(S.D_sim(ic, :), 1);  e = sqrt(sum(S.D_se(ic, :).^2, 1)) / numel(ic);  yt = mean(S.D_th(ic, :), 1);
        plot(ax, lag, yt, '--', 'Color', sets{q, 2}, 'LineWidth', 0.75);
        h(end+1) = errorbar(ax, lag, y, e, sets{q, 3}, 'Color', sets{q, 2}, 'MarkerFaceColor', sets{q, 2}, ...
            'MarkerSize', 3, 'LineWidth', 0.75, 'CapSize', 2); %#ok<AGROW>
        names{end+1} = sets{q, 4}; %#ok<AGROW>
    end
    set(ax, 'XScale', 'log', 'XLim', [1.4e-3 0.3], 'XTick', [0.002 0.01 0.05 0.2], 'XTickLabel', {'0.002', '0.01', '0.05', '0.2'});
    if p == 3, set(ax, 'YScale', 'log'); end
    style(ax);
    xlabel(ax, ['lag ', '{\it', tau, '} (s)'], 'FontName', 'Arial', 'FontSize', 7.5, 'Interpreter', 'tex');
    ylabel(ax, bot{p, 5}, 'FontName', 'Arial', 'FontSize', 7.5, 'Interpreter', 'tex');
    text(ax, 0.97, 0.97, bot{p, 6}, 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
        'FontName', 'Arial', 'FontSize', 6.5);
    ax.UserData = bot{p, 3};
    if p == 1
        lg2 = legend(ax, h, names, 'Box', 'off', 'FontName', 'Arial', 'FontSize', 6, 'TextColor', 'k', 'Location', 'southwest');
        lg2.ItemTokenSize = [14 8];
    end
end

drawnow;
axs = findobj(fig, 'Type', 'axes');
for k = 1:numel(axs)
    if ischar(axs(k).UserData) && ~isempty(axs(k).UserData)
        op = axs(k).OuterPosition;
        annotation(fig, 'textbox', [op(1), op(2) + op(4) - 0.05, 0.03, 0.05], 'String', axs(k).UserData, 'LineStyle', 'none', ...
            'FontName', 'Arial', 'FontSize', 8, 'FontWeight', 'bold', 'Margin', 0, 'VerticalAlignment', 'top', ...
            'HorizontalAlignment', 'left', 'FitBoxToText', 'off');
    end
end
stem = fullfile(root, 'output', 'test_pb', 'fig_pili_thermal_acceptance');
exportgraphics(fig, [stem '.png'], 'Resolution', 600, 'Padding', 'figure');
exportgraphics(fig, [stem '.pdf'], 'ContentType', 'vector', 'Padding', 'figure');
close(fig);
fprintf('wrote %s.png / .pdf\n', stem);
end

function style(ax)
set(ax, 'FontName', 'Arial', 'FontSize', 6.5, 'LineWidth', 0.5, 'TickDir', 'in', 'Box', 'off', 'Color', 'w', ...
    'XColor', 'k', 'YColor', 'k', 'TickLength', [0.02 0.02], 'Layer', 'top');
end
