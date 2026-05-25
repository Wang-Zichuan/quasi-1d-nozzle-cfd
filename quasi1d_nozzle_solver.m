function result = quasi1d_nozzle_solver(params)
gamma = params.gamma;
R = params.R;
nx = params.nx;
dx = params.dx;
area = params.area;
dAreaDx = params.dAreaDx;

[rho, u, p] = initial_condition(params);
U = primitive_to_conservative(rho, u, p, area, gamma);

residualHistory = zeros(params.maxIter, 1);

for iter = 1:params.maxIter
    U = apply_boundary_conditions(U, area, params);
    [rho, u, p, T, a, mach] = conservative_to_primitive(U, area, gamma, R);

    spectralRadius = abs(u) + a;
    dt = params.CFL * dx / max(spectralRadius);

    flux = physical_flux(rho, u, p, U, area);
    interfaceFlux = rusanov_flux(U, flux, area, gamma, R);
    source = zeros(nx, 3);
    source(:, 2) = p .* dAreaDx;

    Unew = U;
    for i = 2:nx - 1
        Unew(i, :) = U(i, :) ...
            - dt / dx * (interfaceFlux(i, :) - interfaceFlux(i - 1, :)) ...
            + dt * source(i, :);
    end

    Unew = apply_boundary_conditions(Unew, area, params);
    residual = max(abs(Unew(2:nx - 1, 1) - U(2:nx - 1, 1)));
    residualHistory(iter) = residual;
    U = Unew;

    if residual < params.resTol
        residualHistory = residualHistory(1:iter);
        break;
    end
end

U = apply_boundary_conditions(U, area, params);
[rho, u, p, T, a, mach] = conservative_to_primitive(U, area, gamma, R);

result.x = params.x;
result.area = area;
result.U = U;
result.rho = rho;
result.u = u;
result.p = p;
result.T = T;
result.a = a;
result.mach = mach;
result.massFlow = rho .* u .* area;
result.residualHistory = residualHistory;
result.iterations = numel(residualHistory);
end

function [rho, u, p] = initial_condition(params)
gamma = params.gamma;
R = params.R;
x = params.x;

mach0 = 0.18 + 1.05 ./ (1.0 + exp(-4.0 * (x - 1.5)));
T = params.T0 ./ (1.0 + 0.5 * (gamma - 1.0) * mach0.^2);
p = params.p0 ./ (1.0 + 0.5 * (gamma - 1.0) * mach0.^2).^(gamma / (gamma - 1.0));
rho = p ./ (R * T);
a = sqrt(gamma * R * T);
u = mach0 .* a;
end

function U = primitive_to_conservative(rho, u, p, area, gamma)
energy = p ./ ((gamma - 1.0) * rho) + 0.5 * u.^2;
U = zeros(numel(rho), 3);
U(:, 1) = rho .* area;
U(:, 2) = rho .* u .* area;
U(:, 3) = rho .* energy .* area;
end

function [rho, u, p, T, a, mach] = conservative_to_primitive(U, area, gamma, R)
rho = U(:, 1) ./ area;
u = U(:, 2) ./ U(:, 1);
energy = U(:, 3) ./ U(:, 1);
p = (gamma - 1.0) * rho .* (energy - 0.5 * u.^2);
p = max(p, 1.0);
T = p ./ (rho * R);
T = max(T, 1.0);
a = sqrt(gamma * R * T);
mach = u ./ a;
end

function flux = physical_flux(rho, u, p, U, area)
flux = zeros(size(U));
flux(:, 1) = rho .* u .* area;
flux(:, 2) = (rho .* u.^2 + p) .* area;
flux(:, 3) = u .* (U(:, 3) ./ area + p) .* area;
end

function interfaceFlux = rusanov_flux(U, flux, area, gamma, R)
nx = size(U, 1);
interfaceFlux = zeros(nx - 1, 3);

for i = 1:nx - 1
    UL = U(i, :);
    UR = U(i + 1, :);
    FL = flux(i, :);
    FR = flux(i + 1, :);

    [rhoL, uL, pL, ~, aL] = state_from_conservative(UL, area(i), gamma, R);
    [rhoR, uR, pR, ~, aR] = state_from_conservative(UR, area(i + 1), gamma, R);
    lambda = max(abs(uL) + aL, abs(uR) + aR);

    interfaceFlux(i, :) = 0.5 * (FL + FR) - 0.5 * lambda * (UR - UL);
end
end

function [rho, u, p, T, a] = state_from_conservative(Urow, areaValue, gamma, R)
rho = Urow(1) / areaValue;
u = Urow(2) / Urow(1);
energy = Urow(3) / Urow(1);
p = max((gamma - 1.0) * rho * (energy - 0.5 * u^2), 1.0);
T = max(p / (rho * R), 1.0);
a = sqrt(gamma * R * T);
end

function U = apply_boundary_conditions(U, area, params)
gamma = params.gamma;
R = params.R;

[rho, u, p, T, a, mach] = conservative_to_primitive(U, area, gamma, R);

machIn = max(min(mach(2), 0.8), 0.01);
Tin = params.T0 / (1.0 + 0.5 * (gamma - 1.0) * machIn^2);
pin = params.p0 / (1.0 + 0.5 * (gamma - 1.0) * machIn^2)^(gamma / (gamma - 1.0));
rhoIn = pin / (R * Tin);
ain = sqrt(gamma * R * Tin);
uin = machIn * ain;
U(1, :) = primitive_to_conservative(rhoIn, uin, pin, area(1), gamma);

if abs(mach(end - 1)) < 1.0
    rhoOut = max(rho(end - 1), 0.05);
    uOut = u(end - 1);
    pOut = params.pb;
    U(end, :) = primitive_to_conservative(rhoOut, uOut, pOut, area(end), gamma);
else
    U(end, :) = U(end - 1, :);
end
end
