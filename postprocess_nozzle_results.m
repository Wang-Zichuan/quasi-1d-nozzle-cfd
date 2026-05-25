function postprocess_nozzle_results(params, result, exact, outputDir)
x = result.x;
area = result.area;

write_result_table(params, result, exact, outputDir);

fig1 = figure("Visible", "off", "Color", "w", "Position", [100, 100, 1200, 900]);
tiledlayout(2, 2, "TileSpacing", "compact", "Padding", "compact");

nexttile;
plot(x, area, "k-", "LineWidth", 1.8);
grid on;
xlabel("x / m");
ylabel("A / A*");
title("Nozzle Area Distribution");

nexttile;
plot(1:result.iterations, result.residualHistory, "b-", "LineWidth", 1.5);
set(gca, "YScale", "log");
grid on;
xlabel("Iteration");
ylabel("Residual");
title("Density Residual History");

nexttile;
plot(x, result.massFlow, "r-", "LineWidth", 1.8);
hold on;
plot(x, exact.massFlow, "k--", "LineWidth", 1.2);
grid on;
xlabel("x / m");
ylabel("\rho u A / (kg/s)");
title("Mass Flow Rate");
legend("CFD", "Exact", "Location", "best");

nexttile;
plot(x, abs(result.mach - exact.mach), "m-", "LineWidth", 1.8);
grid on;
xlabel("x / m");
ylabel("|M_{CFD} - M_{exact}|");
title("Mach Number Error");

exportgraphics(fig1, fullfile(outputDir, "overview.png"), "Resolution", 180);
close(fig1);

fig2 = figure("Visible", "off", "Color", "w", "Position", [100, 100, 1200, 900]);
tiledlayout(2, 2, "TileSpacing", "compact", "Padding", "compact");

nexttile;
plot_with_exact(x, result.mach, exact.mach, "Mach Number", "M");

nexttile;
plot_with_exact(x, result.p / 1000.0, exact.p / 1000.0, "Static Pressure", "p / kPa");

nexttile;
plot_with_exact(x, result.T, exact.T, "Static Temperature", "T / K");

nexttile;
plot_with_exact(x, result.rho, exact.rho, "Density", "\rho / (kg/m^3)");

exportgraphics(fig2, fullfile(outputDir, "flow_variables.png"), "Resolution", 180);
close(fig2);

fig3 = figure("Visible", "off", "Color", "w", "Position", [100, 100, 1200, 500]);
tiledlayout(1, 2, "TileSpacing", "compact", "Padding", "compact");

nexttile;
plot_with_exact(x, result.u, exact.u, "Velocity", "u / (m/s)");

nexttile;
plot(x, result.p / params.p0, "b-", "LineWidth", 1.8);
hold on;
plot(x, result.T / params.T0, "r-", "LineWidth", 1.8);
plot(x, result.rho / (params.p0 / (params.R * params.T0)), "g-", "LineWidth", 1.8);
grid on;
xlabel("x / m");
ylabel("Normalized Value");
title("Normalized Flow Variables");
legend("p/p_0", "T/T_0", "\rho/\rho_0", "Location", "best");

exportgraphics(fig3, fullfile(outputDir, "velocity_and_normalized.png"), "Resolution", 180);
close(fig3);
end

function write_result_table(params, result, exact, outputDir)
rho0 = params.p0 / (params.R * params.T0);
tbl = table( ...
    result.x, ...
    result.area, ...
    result.mach, ...
    exact.mach, ...
    result.p / 1000.0, ...
    exact.p / 1000.0, ...
    result.T, ...
    exact.T, ...
    result.rho, ...
    exact.rho, ...
    result.u, ...
    exact.u, ...
    result.massFlow, ...
    'VariableNames', { ...
    'x_m', 'Area', 'Mach_CFD', 'Mach_Exact', 'p_CFD_kPa', 'p_Exact_kPa', ...
    'T_CFD_K', 'T_Exact_K', 'rho_CFD', 'rho_Exact', 'u_CFD', 'u_Exact', 'MassFlow'});

writetable(tbl, fullfile(outputDir, "nozzle_solution.csv"));

summaryText = [
    "Quasi-1D nozzle CFD summary"
    "----------------------------------------"
    sprintf("Grid points: %d", params.nx)
    sprintf("Iterations: %d", result.iterations)
    sprintf("Final residual: %.6e", result.residualHistory(result.iterations))
    sprintf("Inlet total pressure: %.2f Pa", params.p0)
    sprintf("Inlet total temperature: %.2f K", params.T0)
    sprintf("Outlet back pressure: %.2f Pa", params.pb)
    sprintf("Max Mach (CFD): %.4f", max(result.mach))
    sprintf("Exit Mach (CFD): %.4f", result.mach(end))
    sprintf("Exit Mach (Exact): %.4f", exact.mach(end))
    sprintf("Mass flow variation / mean: %.6e", std(result.massFlow) / mean(result.massFlow))
    sprintf("Reference inlet density: %.4f kg/m^3", rho0)
    ];

fid = fopen(fullfile(outputDir, "summary.txt"), "w");
fprintf(fid, "%s\n", summaryText);
fclose(fid);
end

function plot_with_exact(x, cfdValue, exactValue, chartTitle, yLabelText)
plot(x, cfdValue, "b-", "LineWidth", 1.8);
hold on;
plot(x, exactValue, "k--", "LineWidth", 1.2);
grid on;
xlabel("x / m");
ylabel(yLabelText);
title(chartTitle);
legend("CFD", "Exact", "Location", "best");
end
