function O = observer_design(A, B, C, pd_full, pd_red, iy)
%OBSERVER_DESIGN Full-order and reduced-order observer gains.
%   Full order, single sensor iy: by duality, L' is the state-feedback gain
%   of (A', c'), so state_feedback gives all three methods directly.
%   Full order, all sensors: Sylvester method on the dual pair.
%   Reduced order (order n-1) from sensor iy, which must measure the last
%   state: with x = [z; y],
%     zhat = w + L y,   wdot = (A11 - L A21) w + [(A11 - L A21) L + A12 - L A22] y
%                               + (B1 - L B2) u

n  = size(A,1);
c1 = C(iy,:);

Fd = state_feedback(A.', c1.', pd_full);
O.L_place = Fd.K_place.';
O.L_acker = Fd.K_acker.';
O.L_lyap  = Fd.K_lyap.';
O.L_siso  = O.L_place;
O.agree_siso = Fd.agree;
O.iy = iy;
O.eig_full = sort_eig(eig(A - O.L_siso*c1));
O.err_full = norm(O.eig_full - sort_eig(pd_full), inf);

Fm = real_modal(pd_full);
Gm = ones(size(C,1), n);
Tm = sylvester(A.', -Fm, C.'*Gm);
O.L_mimo   = (Gm/Tm).';
O.eig_mimo = sort_eig(eig(A - O.L_mimo*C));
O.err_mimo = norm(O.eig_mimo - sort_eig(pd_full), inf);

% Reduced order. C(iy,:) equals e_n to finite-difference accuracy (~1e-10),
% so use the exact unit row.
assert(norm(c1 - [zeros(1,n-1), 1], inf) < 1e-8, ...
       'Reduced-order observer needs the measured state last.');
O.c_exact = [zeros(1,n-1), 1];
iz  = 1:n-1;
A11 = A(iz,iz);  A12 = A(iz,n);
A21 = A(n,iz);   A22 = A(n,n);
B1  = B(iz,:);   B2  = B(n,:);

Fr = state_feedback(A11.', A21.', pd_red);
L  = Fr.K_place.';
O.L_red   = L;
O.Ared    = A11 - L*A21;
O.eig_red = sort_eig(eig(O.Ared));
O.err_red = norm(O.eig_red - sort_eig(pd_red), inf);
O.red = struct('Aw', O.Ared, 'By', O.Ared*L + A12 - L*A22, ...
               'Bu', B1 - L*B2, 'L', L);
O.dual_resid = norm(O.L_siso.' - Fd.K_place, inf);
end
