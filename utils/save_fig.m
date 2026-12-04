function save_fig(f, name)
%SAVE_FIG Export a figure to figures/<name>.png at 300 dpi.
dir = fullfile(fileparts(mfilename('fullpath')), '..', 'figures');
exportgraphics(f, fullfile(dir, [name '.png']), 'Resolution', 300, ...
               'BackgroundColor', 'white');
end
