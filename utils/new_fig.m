function f = new_fig(w, h)
%NEW_FIG Figure of the given size in pixels, light theme, readable fonts.
f = figure('Position', [80 80 w h], 'Color', 'w');
if exist('theme', 'file')
    theme(f, 'light');                  % ignore a dark desktop theme
end
set(f, 'DefaultAxesFontSize', 10, 'DefaultLineLineWidth', 1.2);
end
