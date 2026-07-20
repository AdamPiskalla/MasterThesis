function[condnums,Frob,gaps,eigvecs,eigvals_in_columns] = compare_matrices(matrices,k)

total = numel(matrices);

condnums = zeros(total,1);
Frob = zeros(2,total-1); 
gaps = cell(k,total);

eigvecs = cell(1, total); 
eigvals = cell(1, total);
eigvals_in_columns = zeros(k,total);

% Compute eigenpairs
for i = 1:total
    condnums(i) = condest(matrices{1,i});
    [eigvecs{1,i},eigvals{1,i}] = eigs(matrices{1,i},k+5,'smallestabs','Tolerance',1e-16);
    d = diag(eigvals{1,i});
    eigvals_in_columns(:,i) = d(1:k);
end

for i = 2:total
    for j = 1:k
        gap_all = zeros(k,1);
        for l = 1:k+5
            gap_all(l) = subspace(eigvecs{1,i}(:,j),eigvecs{1,i-1}(:,l));
            [minimum, idx] = min(gap_all);
            gaps{j,i} = [idx, minimum];
        end
    end
end

% Compute differences
for i = 1:total-1
    Frob(1,i) = norm(matrices{1,i+1}-matrices{1,i},'fro');
    Frob(2,i) = norm(matrices{1,i+1}-matrices{1,i},'fro')/norm(matrices{1,i},'fro');
end

end