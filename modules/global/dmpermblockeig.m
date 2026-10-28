function [V,D,permutation,failure] = dmpermblockeig(X,switchtosparse)
    
[permutation,aux1,aux2,blocks] = dmperm(spones(X)+speye(length(X)));
Xpermuted = X(permutation,permutation);

D = [];
V = zeros(size(X,1),0);
top = 1;
left = 1;
failure = 0;

for i = 1:length(blocks)-1
    Xi = Xpermuted(blocks(i):blocks(i+1)-1,blocks(i):blocks(i+1)-1);
    [R,fail] = chol(Xi);
    if fail && nnz(Xi)>0
        if length(Xi) > max(switchtosparse,5)
            vi = [];
            di = [];
            for requested = [5 25]
                try
                    [vi,di] = eigs(sparse(Xi),min(requested,length(Xi)-1),'SA');
                    residual = zeros(1,size(vi,2));
                    for j = 1:size(vi,2)
                        residual(j) = norm(Xi*vi(:,j)-vi(:,j)*di(j,j));
                    end
                    trusted = residual <= 1e-10*max(1,norm(Xi,1));
                    vi = vi(:,trusted);
                    di = di(trusted,trusted);
                catch
                    vi = [];
                    di = [];
                end
                if any(diag(di)<0)
                    break
                end
            end
            if ~any(diag(di)<0)
                % No negative eigenpair does not by itself prove PSDness.
                [~,unresolved] = chol(Xi + 1e-12*max(1,norm(Xi,1))*speye(length(Xi)));
                failure = failure || unresolved ~= 0;
            end
        else
            [vi,di] = eig(full(Xi));
        end
        for j = 1:length(di)
            if di(j,j)<=0
                V(top:top+length(Xi)-1,left)=vi(:,j);
                left = left + 1;
                D = blkdiag(D,di(j,j));
            end
        end
    end
    top = top + length(Xi);
end
