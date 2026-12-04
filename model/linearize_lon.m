function [A, B, C, D] = linearize_lon(x, u, P, scheme, step)
%LINEARIZE_LON Jacobians A, B, C, D of f_lon and lon_output at (x, u).
%   Central differences with step 1e-6*max(1,|x_i|) by default.
%   linearize_lon(x, u, P, 'forward', 0.01) reproduces the differencing used
%   for the book's published reference matrices (verification only).

if nargin < 4 || isempty(scheme), scheme = 'central'; end
if nargin < 5, step = []; end
x = x(:);  u = u(:);

A = jac(@(v) f_lon(v, u, P),      x, scheme, step);
B = jac(@(v) f_lon(x, v, P),      u, scheme, step);
C = jac(@(v) lon_output(v, u, P), x, scheme, step);
D = jac(@(v) lon_output(x, v, P), u, scheme, step);
end

function J = jac(fun, v, scheme, step)
f0 = fun(v);
J = zeros(numel(f0), numel(v));
for i = 1:numel(v)
    if isempty(step), h = 1e-6*max(1, abs(v(i))); else, h = step; end
    vp = v;  vp(i) = vp(i) + h;
    if strcmp(scheme, 'forward')
        J(:,i) = (fun(vp) - f0)/h;
    else
        vm = v;  vm(i) = vm(i) - h;
        J(:,i) = (fun(vp) - fun(vm))/(2*h);
    end
end
end
