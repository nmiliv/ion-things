addpath("../support_funs/");

mat = [0, 0; 1, 4];
grain = [10,10];
lerps = zeros(grain);
cellDeltas = 1./(grain - 1);

G.fig = findobj(0, 'name', 'figs');
if isempty(G.fig)
    G.fig = figure();
end
figure(G.fig);
clf;
set(G.fig,...
    'Color', 'white',...
    'Menubar', 'figure', ...
    'NumberTitle', 'off', ...
    'Name', 'figs');

for xIndex = 1:grain(1)
    for yIndex = 1:grain(2)
        lerps(xIndex, yIndex) = lerp2d2(([xIndex,yIndex]-1).*cellDeltas,[1,1],mat);
    end
end

surfl(lerps);
