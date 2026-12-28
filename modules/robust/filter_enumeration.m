function [F,mptmissing] = filter_enumeration(F_xw,Zmodel,x,w,ops,uncertaintyTypes,separatedZmodel,VariableType)

mptmissing = 0;
if length(F_xw) == 0
    F = [];
    return;
else
    
    if any(Zmodel.K.q) || any(Zmodel.K.s) || any(Zmodel.K.e) || any(Zmodel.K.p)
        error('Only polytope uncertainty is supported in vertex enumeration');
    else
        if isempty(intersect(depends(F_xw),getvariables(w)))
            F = F_xw;
        elseif length(uncertaintyTypes)==1 & isequal(uncertaintyTypes{1},'inf-norm')
            
            if any(isinf((separatedZmodel{1}.lb))) | any(isinf(separatedZmodel{1}.ub))
                error('You have unbounded uncertain variables')
            else
                % Project the box onto each constraint's coordinates.
                % Shared adjustable auxiliaries must see the same vertex.
                box = separatedZmodel{1};
                if isempty(VariableType.aux_with_w_dependence)
                    F = [];
                    for j = 1:length(F_xw)
                        F = F + enumerateBox(F_xw(j),w,box,VariableType,ops);
                    end
                else
                    F = enumerateBox(F_xw,w,box,VariableType,ops);
                end
            end
            
        elseif length(uncertaintyTypes)==1 & isequal(uncertaintyTypes{1},'simplex')
            
            k = separatedZmodel{1}.simplexSum;
            n = length(w);
            if k==0
                vertices = sparse(n,1);
            else
                vertices = k*speye(n);
            end
            if ops.verbose
                disp([' - Enumerated ' num2str(size(vertices,2)) ' vertices'])
            end
            % These vertices already satisfy the defining equality by
            % construction, independently of the scaling of its row.
            F = replaceVertices(F_xw,w,vertices,VariableType,ops);
            
            
        else
            % FIX : Assumes all uncertainty in all constraints
            K = Zmodel.K;
            A = -Zmodel.F_struc((1+K.f):(K.f + K.l),2:end);
            b =  Zmodel.F_struc((1+K.f):(K.f + K.l),1);
            
            % Some preprocessing to extract bounds from equality
            % constraints in order to make the uncertainty polytope
            % bounded (required since we are going to run vertex
            % enumeration)
            % We might have x>=0, sum(x)=1, and this code simply extracts
            % the implied bounds x<=1
            [lo,up] = find_lp_bounds(Zmodel.F_struc(1:K.f + K.l,:),K);
            Zmodel.lb = lo;Zmodel.ub = up;
            Zmodel = propagate_bounds_from_equalities(Zmodel);
            up = Zmodel.ub;
            lo = Zmodel.lb;
            upfi = find(~isinf(up));
            lofi = find(~isinf(lo));
            aux = Zmodel;
            aux.F_struc = [aux.F_struc;-lo(lofi) sparse(1:length(lofi),lofi,1,length(lofi),size(A,2))];
            aux.F_struc = [aux.F_struc;up(upfi) -sparse(1:length(upfi),upfi,1,length(upfi),size(A,2))] ;
            aux.K.l = aux.K.l + length(lofi) + length(upfi);
            K = aux.K;
            A = -aux.F_struc((1+K.f):(K.f + K.l),2:end);
            b =  aux.F_struc((1+K.f):(K.f + K.l),1);
            
            % Project onto the affine space E*x=f before enumeration.
            P = [];
            projection = [];
            if any(K.f)
                f = full(aux.F_struc(1:K.f,1));
                E = -full(aux.F_struc(1:K.f,2:end));
                scale = max(abs(E),[],2);
                scale(scale==0) = 1;
                E = bsxfun(@rdivide,E,scale);
                f = f./scale;
                % Use the same numerical rank for a particular solution
                % and the null space, including repeated equality rows.
                [U,S,V] = svd(E,0);
                sigma = diag(S(:,1:min(size(S))));
                r = nnz(sigma>max(size(E))*eps(max(sigma)));
                x0 = V(:,1:r)*((U(:,1:r)'*f)./sigma(1:r));
                En = V(:,r+1:end);
                checkEqualities(x0,Zmodel);
                if isempty(En)
                    % Equalities fix every uncertain coordinate. There is
                    % no reduced polytope to pass to the hull algorithm.
                    scale = abs(b)+sum(abs(A),2)*norm(x0,inf);
                    if any(A*x0-b > 16*eps*(size(A,2)+1)*scale)
                        error('YALMIP:EmptyUncertaintySet','The uncertainty space is infeasible.')
                    end
                    F = replaceVertices(F_xw,w,x0,VariableType,ops);
                    return
                end
                % x = null(E)*z + x0, A*(null(E)*z + x0) <= b
                if size(En,2)==1
                    % Retain the original rows for checking a singleton
                    % whose two projected endpoints round past each other.
                    projection = struct('A',A,'b',b,'origin',x0,'direction',En);
                end
                b = full(b-A*x0);
                A = full(A*En);                
                try
                    P = polytope(A,b);
                catch
                end
            else
                x0 = zeros(size(A,2),1);
                En = speye(size(A,2));
                try
                    P = polytope(full(A),full(b));
                catch
                end
            end
            if ~isempty(P)
                try
                    vertices = extreme(P)';                   
                catch
                    error('The uncertainty space is unbounded (could be an artefact of YALMIPs modelling of nonolinear oeprators).')
                end
            else
                if size(A,2)>1 && ~all(b>0)
                    % Crappy enumeration requires feasible point
                    [x_c,R] = chebyball(A*sdpvar(size(A,2),1) <= b);                   
                else
                    x_c = zeros(size(A,2),1);
                end
                % Keep the projected coordinates at their computed scale.
                % Even a sub-eps endpoint can have a large coefficient.
                vertices = vertexenumerate(A,b,x_c,projection);
            end
            % Map back to original variables
            vertices = repmat(x0,1,size(vertices,2)) + En*vertices;
            
            checkEqualities(vertices,Zmodel);
            if ops.verbose
                disp([' - Enumerated ' num2str(size(vertices,2)) ' vertices'])
            end
            F = replaceVertices(F_xw,w,vertices,VariableType,ops);
        end
    end
end


function F = enumerateBox(G,w,box,VariableType,ops)
used = find(ismember(getvariables(w),depends(G)));
if isempty(used)
    F = G;
    return
end
lb = box.lb(used(:));
ub = box.ub(used(:));
free = find(lb~=ub);
n = numel(free);
% Choose endpoints directly. Adding the width can lose the upper endpoint.
vertices = repmat(lb,1,2^n);
for i = 1:n
    high = logical(bitget(0:2^n-1,n-i+1));
    vertices(free(i),high) = ub(free(i));
end
if ops.verbose
    disp([' - Enumerated ' num2str(size(vertices,2)) ' vertices'])
end
F = replaceVertices(G,w(used),vertices,VariableType,ops);

function F = replaceVertices(F_xw,w,vertices,VariableType,ops)
% Doing LP constraints in a vectorized manner saves a lot of time

F_xw_lp = F_xw(find(is(F_xw,'elementwise')));
F_xw_socp_sdp = F_xw -  F_xw_lp;
F = ([]);

uncAux = [];
if ~isequal(ops.robust.auxreduce,'none') && ~isempty(VariableType.aux_with_w_dependence)
    uncAux = recover(intersect(depends(F_xw),VariableType.aux_with_w_dependence));
end
if ~isempty(uncAux)
    % LP and conic rows at the same vertex share their auxiliaries.
    n = size(vertices,2);
    z = sdpvar(repmat(length(uncAux),1,n),ones(1,n),'full');
    if n==1
        z = {z};
    end
end

if length(F_xw_lp)>0
    rLP = [];
    lp = sdpvar(F_xw_lp);
    for i = 1:size(vertices,2)
        temp = replace(lp,w,vertices(:,i),0);
        if ~isempty(uncAux)
            temp = replace(temp,uncAux,z{i});
        end
        rLP = [rLP;temp];
    end
    
    if isnumeric(rLP)
        if any(rLP(:)<0)
            t = sdpvar(1);
            F = [t;-t-1]>=0;
            return
        end
    else
        [~,index] = uniquesafe(getbase(rLP),'rows');
        F = (rLP(index) >= 0);
    end
end

% Remaining conic stuff
for j = 1:length(F_xw_socp_sdp)
    for i = 1:size(vertices,2)
        temp = replace(F_xw_socp_sdp(j),w,vertices(:,i),0);
        if ~isempty(uncAux)
            temp = replace(temp,uncAux,z{i});
        end
        if length(temp)==0
            continue
        end
        if is(temp,'socp')
            B = getbase(temp);
            % Has this been simplified to norm(constant)<=
            if ~nnz(B(2:end,2:end))
                temp = sdpvar(temp);
                F = F + [temp(1)>=norm(B(2:end,1))];
            else
                F = F + lmi(temp);
            end
        else
            F = F + lmi(temp);
        end
    end
end

function checkEqualities(vertices,Zmodel)
% Dropping a vertex would weaken the robust counterpart. Check the
% backward error of each projected equation instead of filtering points.
if isempty(vertices) || any(~isfinite(vertices(:)))
    error('YALMIP:InvalidVertices','No finite uncertainty vertices were obtained.')
end
if Zmodel.K.f
    A = -Zmodel.F_struc(1:Zmodel.K.f,2:end);
    b = Zmodel.F_struc(1:Zmodel.K.f,1);
    residual = abs(bsxfun(@minus,A*vertices,b));
    scale = bsxfun(@plus,sum(abs(A),2)*max(abs(vertices),[],1),abs(b));
    if any(any(residual>16*eps*(size(A,2)+1)*scale))
        error('YALMIP:InvalidVertices','The vertices do not satisfy the uncertainty equalities.')
    end
end
