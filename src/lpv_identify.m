function [r0, r1, tau1, ocv, vb_fit, c_a1, c_b0, c_b1, c_oc, knots, cost] = ...
    lpv_identify(ib, vb, z, dt, knot_span, lambda)
% LPV_IDENTIFY  Joint identification of the SOC-dependent 1RC ECM
% parameters and the OCV-SOC relationship with the LPV framework.
%
%   [r0, r1, tau1, ocv, vb_fit, c_a1, c_b0, c_b1, c_oc, knots, cost] = ...
%       lpv_identify(ib, vb, z, dt, knot_span, lambda)
%
% The discrete-time 1RC model is written as the LPV input-output model
%   vb(k) = a1*vb(k-1) + b0*ib(k) + b1*ib(k-1) + ocv(z(k)) - a1*ocv(z(k-1)),
% with a1, b0, b1 and the OCV expressed as cubic B-splines in SOC. The
% coefficients are identified in two constrained least-squares stages:
%   Stage 1: identify the pole a1(SOC), constrained to (0, 1);
%   Stage 2: identify b0(SOC), b1(SOC) and OCV(SOC) with a1 fixed.
% An L1 penalty on the variation of the third derivative of each spline
% enforces smoothness.
%
% Inputs
%   ib         current (A), column vector, positive for charge
%   vb         terminal voltage (V), column vector
%   z          SOC (-), column vector, same length as ib
%   dt         sampling period (s)
%   knot_span  number of uniform knot spans over [min(z), max(z)]
%   lambda     regularization coefficients [lambda_a1; lambda_b0; lambda_b1; lambda_ocv]
%
% Outputs
%   r0, r1, tau1, ocv        identified parameters (Ohm, Ohm, s, V) at each sample of z
%   vb_fit                   fitted voltage vb(2:end) with the identified model
%   c_a1, c_b0, c_b1, c_oc   B-spline coefficients of a1, b0, b1 and OCV
%   knots                    knot vector of the B-splines
%   cost                     optimal value of the Stage 2 problem
%
% Requires CVX (http://cvxr.com/cvx) and the Curve Fitting Toolbox.

ib = ib(:); vb = vb(:); z = z(:);
N = length(ib);

degree = 3;
deriv  = 3;
z_min = min(z);
z_max = max(z);
knots = [z_min*ones(1,degree), linspace(z_min, z_max, knot_span+1), z_max*ones(1,degree)];
nbase = length(knots) - degree - 1;

sp    = spmak(knots, eye(nbase));
spd1  = fnval(fnder(sp, 1), z)';      % [N x nbase], first derivative
spd3  = fnval(fnder(sp, deriv), z)';  % [N x nbase], third derivative
sp    = fnval(sp, z)';                % [N x nbase]

FD = spdiags([ones(N-1,1) -ones(N-1,1)], [0 1], N-1, N);   % first-order difference

VB  = vb(2:end);
VB_ = vb(1:end-1);
UB  = ib(2:end);
UB_ = ib(1:end-1);
SP  = sp(2:end,:);
SP_ = sp(1:end-1,:);

PHI = [VB_.*SP_, UB.*SP, UB_.*SP_];

eps_bound = 1e-6;

% Stage 1: identify the pole a1(SOC), constrained to (0,1) for stability.
cvx_begin quiet
    variables theta1(3*nbase) theta2(nbase)
    theta_a1 = theta1(1:nbase);
    minimize( norm(VB - [PHI SP]*[theta1; theta2], 'fro') + lambda(1)*norm(FD*spd3*theta_a1, 1) )
    subject to
        sp*theta_a1 >= eps_bound;
        sp*theta_a1 <= 1 - eps_bound;
cvx_end
c_a1 = theta1(1:nbase);

ETA = SP - (SP_*c_a1).*SP_;

% Stage 2: identify b0(SOC), b1(SOC) and OCV(SOC) given the fixed pole a1.
cvx_begin quiet
    variables theta_b0(nbase) theta_b1(nbase) theta_ocv(nbase)
    minimize( norm(VB - [PHI ETA]*[c_a1; theta_b0; theta_b1; theta_ocv], 'fro') + ...
        lambda(2)*norm(FD*spd3*theta_b0, 1) + ...
        lambda(3)*norm(FD*spd3*theta_b1, 1) + ...
        lambda(4)*norm(FD*spd3*theta_ocv, 1) )
    subject to
        sp*theta_b0 >= eps_bound;
        sp*theta_b1 + (sp*c_a1).*(sp*theta_b0) >= eps_bound;
        spd1*theta_ocv >= eps_bound;
cvx_end
c_b0 = theta_b0;
c_b1 = theta_b1;
c_oc = theta_ocv;
cost = cvx_optval;

vb_fit = PHI*[c_a1; c_b0; c_b1] + ETA*c_oc;

% Recover the physical ECM parameters from a1, b0, b1.
a1   = sp*c_a1;
b0   = sp*c_b0;
b1   = sp*c_b1;
ocv  = sp*c_oc;
tau1 = -dt ./ log(a1);
r0   = b0;
r1   = (b1 + r0.*a1) ./ (1 - a1);

end
