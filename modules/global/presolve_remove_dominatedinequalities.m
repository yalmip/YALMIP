function p = presolve_remove_dominatedinequalities(p)
% For identical left-hand sides keep the smallest upper bound.
if p.K.l>1 && p.feasible
    bA = p.F_struc(p.K.f+(1:p.K.l),:);
    [~,order] = sort(bA(:,1),'ascend');
    bA = bA(order,:);
    keys = bA*[0;randn(size(bA,2)-1,1)];
    remove = findDuplicateRows(bA,keys,2,0);
    if ~isempty(remove)
        p.F_struc(p.K.f+order(remove),:) = [];
        p.K.l = p.K.l-numel(remove);
        if p.options.verbose > 1
            disp(['* Removed ' num2str(numel(remove)) ' dominated inequalities']);
        end
    end
end
