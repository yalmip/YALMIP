function cones = mosekConeBlocks(K,alpha,offset,dual)
% MOSEK shares the SOC type between primal and dual problems. Exponential
% and power cones use types 2 and 4 in the primal, 3 and 5 in the dual.
q = K.q(K.q>0);
p = K.p(K.p>0);
dims = [q(:)' repmat(3,1,K.e) p(:)'];
cones.type = [zeros(1,numel(q)) repmat(2+dual,1,K.e) repmat(4+dual,1,numel(p))];
cones.subptr = 1+[0 cumsum(dims(1:end-1))];
cones.conepar = [zeros(1,numel(q)+K.e) alpha(:)'];
cones.sub = offset+(1:sum(dims));
if K.e
    % MOSEK orders each exponential cone as [z,y,x].
    rows = reshape(sum(q)+(1:3*K.e),3,[]);
    cones.sub(rows) = cones.sub(flipud(rows));
end
