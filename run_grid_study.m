clear;
clc;

gridList = [61, 121, 241];
summary = table();

for k = 1:numel(gridList)
    params.gamma = 1.4;
    params.R = 287.0;
    params.cp = params.gamma * params.R / (params.gamma - 1.0);
    params.CFL = 0.5;
    params.maxIter = 50000;
    params.resTol = 5.0e-8;
    params.nx = gridList(k);
    params.xMin = 0.0;
    params.xMax = 3.0;
    params.p0 = 101325.0;
    params.T0 = 300.0;

    [x, area, dAreaDx] = nozzle_geometry(params.nx, params.xMin, params.xMax);
    params.x = x;
    params.area = area;
    params.dAreaDx = dAreaDx;
    params.dx = x(2) - x(1);
    params.pb = design_back_pressure(params);

    result = quasi1d_nozzle_solver(params);
    exact = quasi1d_exact_solution(params);

    row = table( ...
        params.nx, ...
        result.iterations, ...
        result.residualHistory(end), ...
        result.mach(end), ...
        exact.mach(end), ...
        sqrt(mean((result.mach - exact.mach).^2)), ...
        sqrt(mean(((result.p - exact.p) / 1000.0).^2)), ...
        sqrt(mean((result.T - exact.T).^2)), ...
        std(result.massFlow) / mean(result.massFlow), ...
        'VariableNames', {'N', 'Iterations', 'Residual', 'ExitMachCFD', 'ExitMachExact', ...
        'L2MachError', 'L2PressureErrorKPa', 'L2TemperatureErrorK', 'MassFlowCV'});
    summary = [summary; row]; %#ok<AGROW>
end

outputDir = fullfile(pwd, "results");
if ~exist(outputDir, "dir")
    mkdir(outputDir);
end
writetable(summary, fullfile(outputDir, "grid_study.csv"));
disp(summary);
