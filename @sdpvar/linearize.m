function plin = linearize(p)
% LINEARIZE Linearize SDPVAR object
%
% h = LINEARIZE(p)
%
% Returns linearization p(double(x)) + dp(double(x))*(x-double(x))
% where x is the SDPVAR variables defining the polynomial p(x)
%
% See also SDPVAR, JACOBIAN

if isa(p,'double')
    plin = zeros(size(p));
    return
end

if is(p,'linear') && ~is(p,'compound') && isempty(intersect(getvariables(p),yalmip('extvariables')))
    plin = p;
    return
end

x = recover(differentiationVariables(p));
x0 = double(x);
p0 = double(p);

if isfield(p.extra,'jacobian')
    p = registerjacobian(p);
    J = value(p.extra.jacobian);
else
    J = value(jacobian(reshape(p,[],1),x));
end
% The rows of J correspond to entries of p in column-major order.
plin = reshape(p0(:)+J*(x-x0),size(p));
