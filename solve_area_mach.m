function mach = solve_area_mach(areaRatio, gamma, branch)
if abs(areaRatio - 1.0) < 1.0e-10
    mach = 1.0;
    return;
end

if strcmp(branch, "subsonic")
    bounds = [1.0e-6, 1.0 - 1.0e-6];
else
    bounds = [1.0 + 1.0e-6, 8.0];
end

target = @(m) area_mach_relation(m, gamma) - areaRatio;
mach = fzero(target, bounds);
end

function ratio = area_mach_relation(mach, gamma)
ratio = (1.0 ./ mach) .* ...
    ((2.0 / (gamma + 1.0)) .* (1.0 + 0.5 * (gamma - 1.0) .* mach.^2)) ...
    .^ ((gamma + 1.0) / (2.0 * (gamma - 1.0)));
end
