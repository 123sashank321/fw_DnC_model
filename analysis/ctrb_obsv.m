function S = ctrb_obsv(A, B, C)
%CTRB_OBSV Controllability and observability: rank tests, PBH test, indices,
%   and the partial cases with single inputs, single outputs and every
%   three-sensor subset.

n = size(A,1);
tol = 1e-9*max(1, norm(A));
in_names  = {'de', 'dt'};
out_names = {'q', 'theta', 'Va', 'h'};

S.n = n;
S.rank_ctrb = rank(ctrb(A, B), tol);
S.rank_obsv = rank(obsv(A, C), tol);

% PBH: a mode lambda is controllable iff [A - lambda I, B] has rank n
lam = eig(A);
for k = 1:n
    S.pbh(k).lambda = lam(k);
    S.pbh(k).rank_c = rank([A - lam(k)*eye(n), B], tol);
    S.pbh(k).rank_o = rank([A - lam(k)*eye(n); C], tol);
    S.pbh(k).ctrb   = S.pbh(k).rank_c == n;
    S.pbh(k).obsv   = S.pbh(k).rank_o == n;
end

S.ctrb_index = indices(A, B, tol);
S.obsv_index = indices(A.', C.', tol);      % by duality
S.mu_c = max(S.ctrb_index);
S.mu_o = max(S.obsv_index);

% (k) one input at a time
for j = 1:size(B,2)
    Cj = ctrb(A, B(:,j));
    S.partial_in(j).name  = in_names{j};
    S.partial_in(j).rank  = rank(Cj, tol);
    S.partial_in(j).full  = S.partial_in(j).rank == n;
    S.partial_in(j).sigma_min = min(svd(Cj));
end

% (k) one output at a time; a rank loss names the unobservable direction
for i = 1:size(C,1)
    Oi = obsv(A, C(i,:));
    r = rank(Oi, tol);
    S.partial_out(i).name = out_names{i};
    S.partial_out(i).rank = r;
    S.partial_out(i).full = r == n;
    S.partial_out(i).unobs_dir = [];
    if r < n
        S.partial_out(i).unobs_dir = null(Oi);
    end
end

% (k) every three-sensor subset
sets = nchoosek(1:size(C,1), 3);
for k = 1:size(sets,1)
    S.subsets(k).names = strjoin(out_names(sets(k,:)), ', ');
    S.subsets(k).rank  = rank(obsv(A, C(sets(k,:),:)), tol);
end
end

function idx = indices(A, B, tol)
% Controllability indices by column search over [B, AB, A^2 B, ...]:
% keep a column only if it raises the rank; count survivors per input.
[n, m] = size(B);
idx = zeros(1, m);
M = zeros(n, 0);
for k = 0:n-1
    AkB = A^k*B;
    for j = 1:m
        if size(M,2) < n && rank([M, AkB(:,j)], tol) > rank(M, tol)
            M = [M, AkB(:,j)];                  %#ok<AGROW>
            idx(j) = idx(j) + 1;
        end
    end
end
end
