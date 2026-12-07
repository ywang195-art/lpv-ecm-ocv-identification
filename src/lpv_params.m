function [r0, r1, tau1, ocv, a1, b0, b1] = lpv_params(zq, c_a1, c_b0, c_b1, c_oc, knots, dt)
% LPV_PARAMS  Evaluate the identified LPV model at the SOC values zq
% from the B-spline coefficients returned by lpv_identify. Outside the
% identification SOC range the splines are extrapolated linearly.
%
%   [r0, r1, tau1, ocv, a1, b0, b1] = lpv_params(zq, c_a1, c_b0, c_b1, c_oc, knots, dt)

degree = 3;
nbase  = length(knots) - degree - 1;
sp     = fnxtr(spmak(knots, eye(nbase)), 2);
Bq     = fnval(sp, zq(:))';     % [numel(zq) x nbase]

a1   = Bq*c_a1;
b0   = Bq*c_b0;
b1   = Bq*c_b1;
ocv  = Bq*c_oc;
r0   = b0;
r1   = (b1 + r0.*a1) ./ (1 - a1);
tau1 = -dt ./ log(a1);
end
