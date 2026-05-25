clear;
clc;
close all;

outputDir = fullfile(pwd, "results");
if ~exist(outputDir, "dir")
    mkdir(outputDir);
end

params.gamma = 1.4;
params.R = 287.0;
params.cp = params.gamma * params.R / (params.gamma - 1.0);
params.CFL = 0.5;
params.maxIter = 30000;
params.resTol = 5.0e-8;
params.nx = 121;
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
postprocess_nozzle_results(params, result, exact, outputDir);

fprintf("Quasi-1D nozzle CFD complete.\n");
fprintf("Iterations: %d\n", result.iterations);
fprintf("Final residual: %.3e\n", result.residualHistory(result.iterations));
fprintf("Results saved to: %s\n", outputDir);
