function lightmode(fig)
%LIGHTMODE  White canvas and dark text for print-ready figures.
if nargin < 1, fig = gcf; end
set(fig, 'Color', 'w');
ax = findall(fig, 'Type', 'axes');
for a = ax(:)'
    set(a, 'Color', 'w');
    set(a, 'XColor', [0.15 0.15 0.15], 'YColor', [0.15 0.15 0.15]);
    set(a, 'GridColor', [0.75 0.75 0.75], 'GridAlpha', 0.5, 'FontSize', 10);
    set(a.Title,  'Color', 'k');
    set(a.XLabel, 'Color', 'k');
    set(a.YLabel, 'Color', 'k');
end
lg = findall(fig, 'Type', 'legend');
for l = lg(:)'
    set(l, 'Color', 'w', 'TextColor', 'k', 'EdgeColor', [0.6 0.6 0.6]);
end
drawnow;
end
