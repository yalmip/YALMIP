function dX = apply_recursive_differentiation(model,x,requested,layers)

% The first layer operates directly on the independent variables.
dxi = [];
dxj = [];
dxs = [];
if ~isempty(model.evaluation_scheme) && strcmp(model.evaluation_scheme{1}.group,'eval')
    for j = model.evaluation_scheme{1}.variables
        map = model.evalMap{j};
        if any(requested(map.computes))
            derivative = map.properties.derivative(x(map.variableIndex));
            dxj = [dxj map.variableIndex(:)'];
            if isscalar(map.computes)
                dxi = [dxi repmat(map.computes,1,numel(derivative))];
            else
                dxi = [dxi map.computes(:)'];
            end
            dxs = [dxs;derivative(:)];
        end
    end
end

% The objective and constraints may request different derivative rows.
% The variable ordering and sparsity pattern belong to this model.
pattern = model.callbackCache.derivative;
if isempty(pattern) || ~isequal(requested,pattern.requested)
    pattern = struct;
    pattern.requested = requested;
    pattern.active = any(model.deppattern(requested,model.linearindicies),1);
    pattern.monomials = logical(model.monomtable);
    pattern.mtT = model.monomtable';
    [~,dxj] = ismember(dxj,model.linearindicies);
    dxi1 = [dxi model.linearindicies];
    dxj1 = [dxj 1:length(model.linearindicies)];
    dxs1 = [dxs(:)' ones(length(model.linearindicies),1)'];
    dX = sparse(dxi1,dxj1,dxs1,length(model.c),length(model.linearindicies));    
    pattern.dX0 = dX;
    pattern.index = sub2ind(size(dX),dxi,dxj);
    model.callbackCache.derivative = pattern;
else
    dX = pattern.dX0;
    dX(pattern.index) = dxs;
end
ss = pattern.active;
monomTablePattern = pattern.monomials;
mtT = pattern.mtT;

for i = 1:length(model.evaluation_scheme)
	group = model.evaluation_scheme{i}.group;
	if strcmp(group, 'eval')
        if i>1 && ~isempty(layers{i})
            % Chain all callbacks in this layer in one sparse product.
            % Separate columns keep repeated inputs of a reduction intact.
            layer = layers{i};
            values = cell(numel(layer.maps),1);
            for k = 1:numel(layer.maps)
                map = model.evalMap{layer.maps(k)};
                derivative = map.properties.derivative(x(map.variableIndex));
                values{k} = derivative(:);
            end
            n = numel(layer.inputs);
            local = sparse(layer.rows,1:n,vertcat(values{:}),numel(layer.outputs),n);
            dX(layer.outputs,:) = local*dX(layer.inputs,:);
        end
	elseif strcmp(group, 'monom')
		computed = model.monomials(model.evaluation_scheme{i}.variables);

		% quadratic and bilinear expressions in the bottom layer of
		% the computational tree can be differentiated very easily
		if i == 1
			 BilinearIndex = find(model.variabletype(computed)==1);
			 Bilinears = computed(BilinearIndex);
			 if ~isempty(Bilinears)
				  x1 = model.BilinearsList(Bilinears,1);
				  x2 = model.BilinearsList(Bilinears,2);
				  [~,x1loc] = ismember(x1,model.linearindicies);
				  [~,x2loc] = ismember(x2,model.linearindicies);
				  dX(sub2ind(size(dX),[Bilinears(:);Bilinears(:)],[x1loc;x2loc]))=x([x2;x1]);
			 end
			 QuadraticIndex = find(model.variabletype(computed)==2);
			 Quadratics = computed(QuadraticIndex);
			 if ~isempty(Quadratics)
				  x1 =  model.QuadraticsList(Quadratics,1);
				  [~,x1loc] = ismember(x1,model.linearindicies);
				  dX(sub2ind(size(dX),Quadratics',x1loc))=2*x(x1);
			 end
			 computed([BilinearIndex QuadraticIndex])=[];
		end

		if i > 1
			 % We might have inner derivatives from earlier
			 isBilinear = model.variabletype==1;
			 if all(isBilinear(computed))
				  % Special case quicker. Only bilinear monomials
				  b1 = model.BilinearsList(computed,1);
				  b2 = model.BilinearsList(computed,2);
				  % Scale sparse Jacobian rows without replicating each
				  % factor across all independent variables.
				  n = numel(b1);
				  dp = sparse(1:n,1:n,x(b2),n,n)*dX(b1,:) + ...
				       sparse(1:n,1:n,x(b1),n,n)*dX(b2,:);
				  dX(computed,:) = dp;
			 else
				  compMTP = monomTablePattern(computed,:);
				  for variable = find(ss)
						[dXRows,~,dXVals] = find(dX(:,variable));
						hh = any(compMTP(:,dXRows),2);
						compInd = computed(hh);
						newIndices = compInd(requested(compInd)); % all values for loop
						% Create a working copy of dX(:,variable). Real size isn't
						% length(dXRows)+length(newIndices) but length(unique([dXRows;newIndices']).
						% But it's more efficient to allocate some more memory than calculate the true length.
						dx = sparse(dXRows,1,dXVals, size(dX,1),1, length(dXRows)+length(newIndices));
						for j = newIndices(:)'
							if isBilinear(j)
								 b1 = model.BilinearsList(j,1);
								 b2 = model.BilinearsList(j,2);
								 dp = x(b2)*full(dx(b1))+x(b1)*full(dx(b2));
							else
								 dp = 0;
								 monomsj = mtT(:,j);
								 active = find(monomsj & dx);
								 for k = active(:)'
									monoms = monomsj;
									[s,~,v] = find(monoms);
									k2s = s==k;
									r = v(k2s);
									v(k2s) = r-1;
									ztemp = prod(x(s).^v);
									aux = full(dx(k));
									dp = dp + r*aux*ztemp;
								 end
							end
							dx(j) = real(dp);
						end
						dX(:,variable) = dx(:);
				  end
			 end
		else
			% We are at the bottom layer, so no inner derivatives
			compMTP = monomTablePattern(computed,:);
			for variable = find(ss)
				dx = dX(:,variable);
				fdX = find(dx); % logical(dx); for sparse-matrices, FIND is about as fast.
				hh = any(compMTP(:,fdX),2); %#ok<FNDSB>
				compInd = computed(hh);
				for j = compInd(requested(compInd))
					k = model.linearindicies(variable);
					monoms = mtT(:,j);
					
					[s,~,v] = find(monoms);
					k2s = s==k;
					r = v(k2s);
					v(k2s) = r-1;
					dp = r*prod(x(s).^v);
					dX(j,variable) = real(dp);
				end
			end
		end
	end
end
end
