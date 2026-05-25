function [x, area, dAreaDx] = nozzle_geometry(nx, xMin, xMax)
x = linspace(xMin, xMax, nx).';
area = 1.0 + 2.2 * (x - 1.5).^2;
dAreaDx = 4.4 * (x - 1.5);
end
