function pb = design_back_pressure(params)
exact = quasi1d_exact_solution(params);
pb = exact.p(end);
end
