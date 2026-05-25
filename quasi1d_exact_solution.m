function exact = quasi1d_exact_solution(params)
gamma = params.gamma;
R = params.R;
x = params.x;
area = params.area;
[~, throatIndex] = min(area);
areaRatio = area / min(area);

mach = zeros(size(x));
for i = 1:numel(x)
    if i <= throatIndex
        mach(i) = solve_area_mach(areaRatio(i), gamma, "subsonic");
    else
        mach(i) = solve_area_mach(areaRatio(i), gamma, "supersonic");
    end
end

T = params.T0 ./ (1.0 + 0.5 * (gamma - 1.0) * mach.^2);
p = params.p0 ./ (1.0 + 0.5 * (gamma - 1.0) * mach.^2).^(gamma / (gamma - 1.0));
rho = p ./ (R * T);
a = sqrt(gamma * R * T);
u = mach .* a;

exact.x = x;
exact.area = area;
exact.mach = mach;
exact.T = T;
exact.p = p;
exact.rho = rho;
exact.u = u;
exact.massFlow = rho .* u .* area;
end
