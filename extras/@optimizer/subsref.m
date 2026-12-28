function varargout = subsref(self,subs)

if isequal(subs.type,'()')
    
    % Previously not allowed and user was to use cell format for some now
    % forgotten reason (ideas about other functionalities for () perhaps)
    % We support it now though, so throw to the previously required {}
    subs.type ='{}';
    [varargout{1:nargout}] = subsref(self,subs);
    
elseif isequal(subs.type,'.')
    
    if length(subs) == 1
        switch subs.subs
            case 'options'
                varargout{1} = self.model.options;
            case 'model'
                varargout{1} = self.model;
            otherwise
                error('Field not accesible. You can only acsess P.options')
        end
    else
        error('Field not accesible. You can only acsess P.options')
    end
    
elseif isequal(subs.type,'{}')
       
    % User has typed X();
    if isempty(subs.subs)
        subs.subs = {[]};
    else
        % Flatten the expression to account for various cell calls
        aux = {};
        for i = 1:length(subs.subs)
            if isa(subs.subs{i},'cell')
                for j = 1:length(subs.subs{i});
                    aux = {aux{:},subs.subs{i}{j}};
                end
            else
                aux = {aux{:},subs.subs{i}};
            end
        end
        subs.subs = aux;
    end
    
    if length(self.dimin)==0
        if length(subs.subs)==1
            if ~isempty(subs.subs{1})
                error('No parameters left to assign.');
            end
        elseif length(subs.subs)>1
            error('No parameters left to assign.');
        end
    end
    
    NoSolve = 0;
    % Check for nosolve flag
    if length(subs.subs)>0 && isequal(subs.subs{end},'nosolve')
        NoSolve = 1;
        subs.subs = {subs.subs{1:end-1}};   
    end
          
    if isa(subs.subs{1},'lmi') || isa(subs.subs{1},'constraint')
        % User instantiates as P{[x == 1, y == ...]}
        List = subs.subs{1};
        for i = 2:length(subs.subs)
            List = [List, subs.subs{i}];
        end
        subs.subs = parameterAssignments(self,List);
    end
    
    if ~isempty(self.ParametricSolution)
        x = subs.subs{1};
        x = x(:);
        [found,j] = isinside(self.ParametricSolution{1}.Pn,x);
        if found
            j = j(1);
            u = self.ParametricSolution{1}.Fi{j}*x + self.ParametricSolution{1}.Gi{j};
            u = reshape(u,self.dimoutOrig{1});
            varargout{1} = u;
            varargout{2} = 0;
        else
            varargout{1} = nan(self.dimoutOrig{1});
            varargout{2} = 1;
        end
        return
    end
    
    % This is not really supported yet...
    if isa(subs.subs{1},'sdpvar')
        varargout{1} = yalmip('definemulti','optimizer_operator',subs(1).subs{1},self,self.dimout);
        return
    end
    
    if ~isempty(self.diminOrig)
       
        % Check number of cells
        if length(subs.subs)~=length(self.diminOrig) && ~isempty(self.diminOrig)
            error('The number of cell elements in input does not match OPTIMIZER declaration');
        end
        
        % MATLAB concatenation can cast the whole sample to an integer
        % or single, rounding other blocks and even turning missing NaNs
        % into zeros. Convert once per input before packing the samples.
        for i = 1:length(subs.subs)
            if ~isa(subs.subs{i},'double') && (isnumeric(subs.subs{i}) || islogical(subs.subs{i}))
                subs.subs{i} = double(subs.subs{i});
            end
            if self.complexInput(i)
                subs.subs{i} = [real(subs.subs{i});imag(subs.subs{i})];
            end
        end
        
        % Reject invalid single inputs. Batched calls handle NaNs per sample.
        for i = 1:length(subs.subs)
            if numel(subs.subs{i})==prod(self.diminOrig{i}) && any(isnan(subs.subs{i}(:))) && ...
                    ~NoSolve && ~any(cellfun('isempty',subs.subs))
                sol = cell(1,length(self.dimoutOrig));
                for j = 1:length(sol)
                    dims = self.dimoutOrig{j};
                    if self.complexOutput(j)
                        dims(1) = dims(1)/2;
                    end
                    sol{j} = nan(dims);
                end
                if length(sol)==1
                    sol = sol{1};
                end
                varargout{1} = sol;
                varargout{2} = -10;
                varargout{3} = yalmiperror(-10);
                varargout{4} = []; 
                varargout{5} = self; 
                varargout{6} = self; 
                return
            end
        end
        
        
        % If blocked call, check so that there are as many blocks for every
        % argument. Note, we only analyze instantiated blocks
        dimBlocks = nan(length(subs.subs),1);
        for i = 1:length(subs.subs)
            dimBlocks(i) = numel(subs.subs{i}) / prod(self.diminOrig{i});
        end
        if any(dimBlocks>1) && any(dimBlocks==0)
            error('Blocked data in partial instantiation is not possible');
        end
        if all(dimBlocks)
            if ~isnan(dimBlocks)
                if ~all(dimBlocks == dimBlocks(i))
                    error('Dimension mismatch on the input arguments compared to definition');
                end
                if any(dimBlocks ~= fix(dimBlocks))
                    error('Dimension mismatch on the input arguments compared to definition');
                end
            end
        end
        
        % An optimizer declared with [] as its input runs once (0/0).
        nBlocks = max([1;dimBlocks]);
        if NoSolve && nBlocks>1
            error('YALMIP:optimizer:BatchedNoSolve', ...
                'Use one sample per ''nosolve'' call and concatenate the resulting optimizers to combine scenarios.')
        end
        invalidData = false(1,nBlocks);
        
        left = ones(1,length(subs.subs));
        aux = [];
        % aux2 = [];
        suppliedData = [];
        for i = 1:nBlocks
            aux2 = [];
            try
                for j = 1:length(subs.subs)
                    data = subs.subs{j};
                    if isempty(data)
                        temp = nan(self.diminOrig{j});
                        temp = temp(:);
                        suppliedData(j) = 0;
                    else
                        % Fold all pages into the last subscript, even if
                        % dimension three is one. Sparse data require two.
                        if ndims(data)>2
                            temp = data(:,left(j):self.diminOrig{j}(2)+left(j)-1,:);
                        else
                            temp = data(:,left(j):self.diminOrig{j}(2)+left(j)-1);
                        end
                        % Only omitted blocks use NaNs to mark free inputs.
                        % An explicit NaN invalidates this entire sample.
                        if any(isnan(temp(:)))
                            invalidData(i) = true;
                            temp(:) = 0;
                        end
                        layout = self.input.layout{j};
                        if ~isempty(layout)
                            values = [0;temp(:)];
                            if any(values(1+layout(:,1))~=values(1+layout(:,2)))
                                invalidData(i) = true;
                            end
                        end
                        suppliedData(j) = 1;
                    end
                    temp = temp(:);
                    temp = temp(self.mask{j});
                    aux2 = [aux2;temp];
                    left(j) = left(j) + self.diminOrig{j}(2);
                end
            catch
                error('The dimension on a supplied parameter value does not match the definition.');
            end
            %left = left + self.diminOrig{1}(2);
            aux = [aux aux2];
        end
        subs.subs = aux;
        
        % Input is now given as [x1 x2 ... xn]
        u = [];
        %  nBlocks = dimBlocks(1);
        start = 1;
    else
        u = [];
        start = 0;
        nBlocks = 1;
        invalidData = false;
    end
    
    % Preserve declaration order when writing parameters back into the
    % original solution. A logical membership mask would sort the values.
    parameterMap = self.orginal_parameterIndex;
    if numel(parameterMap)~=numel(self.model.parameterIndex)
        [~,parameterMap] = ismember(self.model.used_variables(self.model.parameterIndex),self.orginal_usedvariables);
    end
    initialGuessWarningIssued = false;

    for i = 1:nBlocks
        
        if ~isempty(self.diminOrig)
            thisData = subs.subs(:,start:start + self.dimin(2)-1);
        else
            thisData = [];
        end
        
        originalModel = self.model;
        
        missing = isnan(thisData);
        if invalidData(i) && (NoSolve || any(missing))
            self.model.infeasible = 1;
            self.model.invalidParameters = true;
        elseif invalidData(i)
            % Inconsistent repeated entries, nonzero structural zeros and
            % explicit NaNs are invalid only for the affected sample.
            output = createOutputStructure(-10);
            u = [u nan(self.dimout)];
            varargout{2}(i) = output.problem;
            varargout{3}{i} = yalmiperror(output.problem);
            varargout{4}{i} = [];
            start = start + self.dimin(2);
            continue
        end
        if any(missing)
            % Partial elimination
            self.instatiatedvalues(parameterMap(~missing)) = thisData(~missing);
            currentParametricIndex = self.model.parameterIndex(~missing);
            thisData = thisData(~missing);
                        
            allParametricIndex = self.model.parameterIndex;
            
            [self.model,keptvariablesIndex] = instantiate(self,currentParametricIndex,thisData(:),allParametricIndex,false);
            if self.model.infeasible
                self.model = failedInstance(originalModel,self.model);
                keptvariablesIndex = 1:length(self.model.c);
            end
            % The cached primal is already in fully instantiated solver
            % coordinates. The remaining parameters have no entries in it.
            self.restartInfo = [];
            
            % Update as new optimizer in remaining variables, remap
            % parameters to currently used variables                                   
            remainingParametersIndex = setdiff(allParametricIndex,currentParametricIndex,'stable');            
            [~,loc] = ismember(remainingParametersIndex,keptvariablesIndex);
            self.model.parameterIndex = loc;

            self.dimin = [length(self.model.parameterIndex) 1];                     
            self.diminOrig = {self.diminOrig{find(~suppliedData)}};
            self.input.xoriginal = {self.input.xoriginal{find(~suppliedData)}};
            self.input.layout = self.input.layout(~suppliedData);
            self.input.stochastics = self.input.stochastics(~suppliedData);
            self.complexInput = self.complexInput(~suppliedData);
            self.mask = {self.mask{find(~suppliedData)}};
            self = optimizer_precalc(self);
            varargout{1} = self;
            return
        else                                   
            if self.model.options.warmstart && ~NoSolve && ( nargout < 5 ) && ~initialGuessWarningIssued
                warning('If you intend to use initial guesses, you must use a fifth output as [sol,problem,~,~,P] = P(p)');
                initialGuessWarningIssued = true;
            end
    
            % Standard case where we eliminate all variables left
            self.instatiatedvalues(parameterMap) = thisData(:);
            [self.model,keptvariablesIndex] = instantiate(self,self.model.parameterIndex,thisData(:),self.model.parameterIndex,false);
        end

        if ~NoSolve && ~self.model.infeasible && isfield(self.model,'callbackModels')
            self.model = expandCallbackScenarios(self);
        end
        % Equality presolve helps with operators such as log.
        self.model.presolveequalities = length(self.model.evalMap) > 0;
        if ~NoSolve && ~self.model.infeasible && ~isempty(self.model.semicont_variables)
            self.model = restrictSemicontinuousDomains(self.model);
        end
        if NoSolve && self.model.infeasible
            self.model = failedInstance(originalModel,self.model);
        end
        if ~self.model.infeasible || NoSolve
            if ~self.model.options.warmstart
                self.model.x0 = [];
            elseif isstruct(self.lastsolution) && ...
                    isequal(self.lastsolution.variables,self.model.used_variables) && ...
                    numel(self.lastsolution.primal)==numel(self.model.c)
                % Substitution can change the solver columns between
                % samples. Only reuse a start with the same variable order.
                self.model.x0 = self.lastsolution.primal;
                fixed = self.model.lb==self.model.ub;
                self.model.x0(fixed) = self.model.lb(fixed);
                if ~isempty(self.restartInfo) && self.lastsolution.nrows==size(self.model.F_struc,1)
                    self.model.restartInfo = self.restartInfo;
                end
            end
            if NoSolve
                % We just returns the presolved model
                self.model.parameterIndex = [];
                self.dimin = [];                
                self.diminOrig = {};                         
                varargout{1} = self;
                return
            elseif isempty(self.model.c)
                % All constraints were checked during parameter elimination.
                output = createOutputStructure(0);
            elseif ~solverSupportsModel(self.model)
                % Forced solver selection permits nonlinear parameters at
                % export. The instantiated model must actually be supported.
                output = createOutputStructure(-4);
            else
                output = solveInstance(self.model);
            end

            self.restartInfo = [];
            
            if output.problem == 0 && self.model.options.warmstart
                self.lastsolution = struct('variables',self.model.used_variables, ...
                    'primal',output.Primal(:),'nrows',size(self.model.F_struc,1));
                if isfield( output, 'restartInfo' )
                    self.restartInfo = output.restartInfo;
                end
            end
            x = self.instatiatedvalues;
            if isempty(output.Primal)
                v = find(ismember(self.orginal_usedvariables,self.model.used_variables));
                x(v) = nan(length(v),1);
            else
                if isfield(self.model,'scenarioWidth')
                    % Additional scenario columns are internal to the solve.
                    output.Primal = output.Primal(1:self.model.scenarioWidth);
                end
                x(ismember(self.orginal_usedvariables,self.model.used_variables)) = output.Primal;
            end
            output.Primal = x;
            
        else
            output.problem = 1;
            if isfield(self.model,'invalidParameters')
                output.problem = -10;
            end
            output.Primal = nan(size(self.instatiatedvalues));
            output.Dual = [];
        end
        originalModel.precalc = self.model.precalc;
        self.model = originalModel;
        
        if output.problem==1 || output.problem==-10 || output.problem==-4
            output.Primal = output.Primal+nan;
            u = [u nan(self.dimout)];
        elseif isempty(self.output.z)
            if ~isempty(output.Primal)
                % Make sure we map index 0 to Nans
                % 0 corresponds to variables which weren't visible in
                % problem
                output.Primal = [nan;output.Primal];
                u = [u reshape(output.Primal(1+self.map),self.dimout)];
            else
                u = [u reshape(0*self.map+nan,self.dimout)];
            end
        else
            if ~isempty(output.Primal)
                u = [u evaluateOutput(self,output.Primal)];
                output.Primal = [nan;output.Primal];
            end
        end
        varargout{2}(i) = output.problem;
        varargout{3}{i} = yalmiperror(output.problem);
        varargout{4}{i} = output.Dual;
        if ~isempty(self.dimin)
            start = start + self.dimin(2);
        end
    end
    if length(self.dimoutOrig)==1 && ~self.complexOutput(1) && ...
            length(self.dimoutOrig{1})==2 && self.dimoutOrig{1}(2)==1
        varargout{1} = u;
    else
        % Each sample adds columns to every requested output, including
        % a single real matrix. For N-D arrays preserve the trailing pages.
        allu = cell(1, length(self.dimoutOrig));
        top = 1;
        for i = 1:length(self.dimoutOrig)
            dims = self.dimoutOrig{i};
            n = prod(dims);
            block = u(top:top+n-1,:);
            if self.complexOutput(i)
                dims(1) = dims(1)/2;
                block = reshape(block,2*dims(1),[]);
                block = complex(block(1:dims(1),:),block(dims(1)+1:end,:));
            end
            if nBlocks>1 && length(dims)>2
                block = permute(reshape(block,dims(1),dims(2),[],nBlocks),[1 2 4 3]);
            end
            dims(2) = dims(2)*nBlocks;
            allu{i} = reshape(block,dims);
            top = top+n;
        end
        if length(self.dimoutOrig)>1
            varargout{1} = allu;
        else
            varargout{1} = allu{1};
        end
    end
    varargout{5} = self;
    varargout{6} = output;
end

function model = failedInstance(model,failed)
% Elimination can stop midway. Keep a consistent model and propagate the
% status when the remaining inputs are assigned or scenarios are merged.
model.infeasible = 1;
if isfield(failed,'invalidParameters')
    model.invalidParameters = true;
end

function u = evaluateOutput(self,primal)
% Nested operators use VALUE on the active solution. Install the sample
% only during evaluation, even if an output callback throws.
previous = yalmip('getsolution');
cleanup = onCleanup(@()restoreSolution(previous));
sample.variables = self.orginal_usedvariables(:);
sample.optvar = primal;
j = self.orginal_parameterIndex;
sample.optvar(j) = self.instatiatedvalues(j);
yalmip('setallsolution',sample);
u = reshape(double(self.output.expression),self.dimout);

function restoreSolution(previous)
yalmip('setallsolution',previous);
yalmip('setvalues',previous.values);

function output = solveInstance(model)
% Substitution can leave tiny coefficients even when the constant is
% large, e.g. p*x <= 1e5*p. Scale only equality and LP rows, never
% individual coordinates of a cone.
n = model.K.f + model.K.l;
scale = full(max(abs(model.F_struc(1:n,2:end)),[],2));
rows = find(scale>0 & scale<sqrt(eps));
if ~isempty(rows)
    rows = rows(isfinite(model.F_struc(rows,1)./scale(rows)));
end
if ~isempty(rows)
    [i,j,v] = find(model.F_struc(rows,:));
    model.F_struc(rows,:) = sparse(i,j,v(:)./scale(rows(i(:))),numel(rows),size(model.F_struc,2));
end
output = feval(model.solver.call,model);
if ~isempty(rows) && isnumeric(output.Dual) && isvector(output.Dual) && numel(output.Dual)>=n
    % Return multipliers in the original row units, preserving orientation.
    d = output.Dual(rows);
    output.Dual(rows) = d(:)./scale(rows);
end

function model = restrictSemicontinuousDomains(model)
% Solver adapters can fold singleton rows into the optional interval.
% Original interval bounds are already in lb/ub. Remaining singleton
% rows are mandatory, so first rule out any branches they exclude.
j = model.semicont_variables;
[L,U] = find_lp_bounds(model.F_struc,struct('f',model.K.f,'l',model.K.l));
zero = L(j)<=0 & U(j)>=0;
interval = max(L(j),model.lb(j))<=min(U(j),model.ub(j));
if any(~zero & ~interval)
    model.infeasible = 1;
    return
end
model.lb(j(~interval)) = 0;
model.ub(j(~interval)) = 0;
model.semicont_variables = j(zero & interval);

function [model,kept] = instantiate(self,removed,data,parameters,preserveColumns)
partial = numel(removed)<numel(parameters);
if isempty(removed) || ~isfield(self.model,'callbackModels') || self.model.infeasible
    if partial
        self.model.parameterIndex = removed;
        self = optimizer_precalc(self);
    end
    [model,kept] = eliminatevariables(self.model,removed,data,parameters,preserveColumns);
    return
end

% Each member has the same parameter and output layout, but a different
% substitution for at least one callback. Merge the reduced members with
% their original scenario counts.
members = self.model.callbackModels;
remaining = setdiff(parameters,removed,'stable');
for i = 1:numel(members)
    part = self;
    part.model = members{i};
    [model,kept] = instantiate(part,removed,data,parameters,true);
    if model.infeasible
        return
    end
    [~,model.parameterIndex] = ismember(remaining,kept);
    part.model = model;
    if partial
        part = optimizer_precalc(part);
    end
    members{i} = part;
end
merged = horzcat(members{:});
model = merged.model;
model.options = self.model.options;

function cells = parameterAssignments(self,List)
% Read scalar equalities c+a*p=0, then pack the values in the declared
% input layout. Coefficient signs and row order can differ within a block.
id = 'YALMIP:optimizer:InvalidAssignment';
if ~all(is(List,'equality'))
    error(id,'Use equalities to assign optimizer parameters.')
end
indices = [];
values = [];
for i = 1:length(List)
    B = getbase(List(i));
    if ~isreal(B)
        B = [real(B);imag(B)];
    end
    % Structured inputs include identities such as 0 == 0. Keep rows
    % with a nonzero constant so inconsistent assignments still fail.
    B = B(any(B,2),:);
    vars = getvariables(List(i));
    [r,c,a] = find(B(:,2:end));
    if numel(r)~=size(B,1) || numel(unique(r))~=size(B,1)
        error(id,'Each equality row must fix one parameter.')
    end
    indices = [indices;reshape(vars(c),[],1)];
    values = [values;full(-B(r,1))./a(:)];
end
[indices,first,group] = unique(indices);
active = self.model.used_variables(self.model.parameterIndex);
if any(~ismember(indices,active)) || any(values~=values(first(group)))
    error(id,'Assignments must specify consistent values for active parameters.')
end
values = values(first);
cells = cell(1,length(self.diminOrig));
for j = 1:length(cells)
    input = self.input.xoriginal{j};
    [assigned,loc] = ismember(getvariables(input),indices);
    if any(assigned)
        if ~all(assigned)
            error(id,'Specify all entries of an input block or omit the block.')
        end
        cells{j} = reshape(getbase(input)*[1;values(loc(:))],size(input));
    end
end
