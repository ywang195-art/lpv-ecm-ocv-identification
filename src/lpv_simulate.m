function vb_sim = lpv_simulate(ib, z, c_a1, c_b0, c_b1, c_oc, knots)
% LPV_SIMULATE  Free-run simulation of the identified LPV model: the
% terminal voltage is predicted from the current ib and the SOC z only,
% without any measured voltage.
%
%   vb_sim = lpv_simulate(ib, z, c_a1, c_b0, c_b1, c_oc, knots)

ib = ib(:); N = length(ib);
[~, ~, ~, ocv, a1, b0, b1] = lpv_params(z, c_a1, c_b0, c_b1, c_oc, knots, 1);

vb_sim = zeros(N, 1);
vb_sim(1) = b0(1)*ib(1) + ocv(1);       % initial state: relaxed battery
for k = 1:N-1
    vb_sim(k+1) = a1(k)*vb_sim(k) + b1(k)*ib(k) + b0(k+1)*ib(k+1) ...
        + ocv(k+1) - a1(k)*ocv(k);
end
end
