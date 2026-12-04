function print_mat(name, M, fmt)
%PRINT_MAT Print a matrix to the command window with a name.
if nargin < 3, fmt = '%11.4f'; end
fprintf('    %s =\n', name);
for r = 1:size(M,1)
    fprintf(['      ' repmat(fmt, 1, size(M,2)) '\n'], M(r,:));
end
end
