function output = callsedumi(model)

% Retrieve needed data
options = model.options;
F_struc = model.F_struc;
c       = model.c;
K       = model.K;
ub      = model.ub;
lb      = model.lb;

% Create the parameter structure
pars = options.sedumi;
pars.fid = double(options.verbose);

% *********************************************
% Bounded variables converted to constraints
% N.B. Only happens when caller is BNB
% *********************************************
if ~isempty(ub)
    [F_struc,K] = addStructureBounds(F_struc,K,ub,lb);
end
% Sedumi does not like when diagonals SDP elements appear in LP cone
[F_struc,K,removed] = removeRedundantSedumiRows(F_struc,K);

% Avoid bug (by design?) in SeDuMi on 1D second order cones
padded = [];
if any(K.q == 2)
    small = K.q == 2;
    [F_struc,K] = fix1Dqcone(F_struc,K);
    ends = K.f+K.l+cumsum(K.q);
    padded = ends(small);
end

if options.savedebug
    save sedumidebug F_struc c K pars
end

% *********************************************
% Call SeDuMi
% *********************************************
if options.showprogress;showprogress(['Calling ' model.solver.tag],options.showprogress);end

warnState = warning;
solvertime = tic;
initialinfo = [];
try
    [x_s,y_s,info] = sedumi(-F_struc(:,2:end),-c,F_struc(:,1),K,pars);
    % SeDuMi can stall when free variables are embedded in a second
    % Lorentz cone. A negative feasibility ratio alone cannot distinguish
    % infeasibility from unboundedness. Retry the same model with free
    % variables split into positive and negative parts.
    if K.f>0 && any(K.q) && (~isfield(pars,'free') || pars.free) && ...
            isfield(info,'dinf') && (info.numerr>0 || ...
            (~info.pinf && ~info.dinf && info.feasratio<0))
        split = pars;
        split.free = 0;
        try
            [xs,ys,alternate] = sedumi(-F_struc(:,2:end),-c,F_struc(:,1),K,split);
            if isfield(alternate,'dinf') && alternate.numerr==0 && ...
                    (alternate.pinf || alternate.dinf || alternate.feasratio>=0.98)
                initialinfo = info;
                info = alternate;
                x_s = xs;
                y_s = ys;
                pars = split;
            end
        catch
            % A failed retry must not trigger the artificial bounds below.
        end
    end
catch
    if strfind(lasterr,'Out of memory')
        error(lasterr)
    end
    try
        if options.verbose > 0
            disp(' ');
            disp('SeDuMi had unexplained problems, maybe due to linear dependence?')
            disp('YALMIP tweaks the problem (adds 1e6 magnitude bounds on all variables) and restarts...')            
            disp(' ');
        end
        % Boring issue in sedumi for trivial problem min x+y, s.t x+y>0
        n = length(c);
        [F_struc,K] = addStructureBounds(F_struc,K,ones(n,1)*1e6,-ones(n,1)*1e6);
        [x_s,y_s,info] = sedumi(-F_struc(:,2:end),-c,F_struc(:,1),K,pars);
        x_s((1:2*n)+K.f)=[];
        K.l=K.l-2*n;
    catch
        disp('Nope, unexplained crash in SeDuMi! (could be memory issues or wrong binary)')
        disp('Make sure you have a recent and compiled version')
        disp(' ')        
        disp(' ')        
        disp('For better diagnostics, use sdpsettings(''debug'',1)')        
        disp(' ')        
        disp(' ')                
    end
end
warning(warnState);
solvertime = toc(solvertime);

% Internal format
Primal = y_s; 
Dual   = x_s;
% Recover the original constraint ordering. The SDP diagonal carries
% the multiplier of a redundant linear row, so its LP dual can be zero.
if ~isempty(Dual)
    Dual(padded) = [];
    if ~isempty(removed)
        keep = true(numel(Dual)+numel(removed),1);
        keep(removed) = false;
        restored = zeros(size(keep));
        restored(keep) = Dual;
        Dual = restored;
    end
end

if info.pinf==1 && ~isfield(info,'dinf')
    % SeDuMi can detect an inconsistent linear system before iterating.
    % Only pinf is returned. Its dual ray is not a primal solution.
    problem = 2;
    Primal = nan(numel(c),1);
else
    problem = sedumiStatus(info,options,c,y_s);
    if K.f>0 && any(K.q) && ~info.pinf && ~info.dinf && info.feasratio<0
        % Neither an objective magnitude nor a ratio near -1 specifies
        % which side is infeasible if both formulations are inconclusive.
        problem = 4;
    end
end

% SeDuMi's pinf certifies infeasibility of the dual of the submitted
% model. Its improving direction proves unboundedness only if there is
% a feasible point. A zero constant column already gives one at y = 0.
feasibilityinfo = [];
if problem == 2 && ~isempty(F_struc) && any(F_struc(:,1))
    feasibilityPars = pars;
    feasibilityPars.fid = 0;
    checktime = tic;
    problem = 12;
    try
        [~,~,feasibilityinfo] = sedumi(-F_struc(:,2:end),zeros(size(c)),F_struc(:,1),K,feasibilityPars);
        if isfield(feasibilityinfo,'dinf') && feasibilityinfo.numerr == 0
            if feasibilityinfo.dinf
                problem = 1;
            elseif ~feasibilityinfo.pinf && feasibilityinfo.feasratio >= 0.98
                problem = 2;
            end
        end
    catch
        % Keep the ambiguous status if the feasibility check failed.
    end
    warning(warnState);
    solvertime = solvertime + toc(checktime);
end

% Save ALL data sent to solver
if options.savesolverinput
    solverinput.A = -F_struc(:,2:end);
    solverinput.c = F_struc(:,1);
    solverinput.b = -c;
    solverinput.K = K;
    solverinput.pars = pars;
else
    solverinput = [];
end

% Save ALL data from the solution?
if options.savesolveroutput
    solveroutput.x = x_s;
    solveroutput.y = y_s;
    solveroutput.info = info;
    if ~isempty(initialinfo)
        solveroutput.initialinfo = initialinfo;
    end
    if ~isempty(feasibilityinfo)
        solveroutput.feasibilityinfo = feasibilityinfo;
    end
else
    solveroutput = [];
end

% Standard interface
output = createOutputStructure(Primal,Dual,[],problem,model.solver.tag,solverinput,solveroutput,solvertime);

function problem = sedumiStatus(info,options,c,y_s)
problem = 0;
pinf = info.dinf;
dinf = info.pinf;

% We can only report one error, use priorities
if (problem==0) & (pinf==1)
    problem = 1; % Primal infeasability
end

if (problem==0) & (dinf==1)
    problem = 2; % Dual infeasability
end

if (problem==0) & (info.numerr==1) | (info.numerr==2)
    problem = 4; %Numerical problems
end

if (problem==0) & (info.iter >= options.sedumi.maxiter)
    % Did we need exactly maxiter iterations to find optimum
    if (pinf==0) & (dinf==0) & (info.numerr==0)
        problem = 0; % Yes
    else
        problem = 3; % No, we are not optimal yet
    end
end

if (problem==0) & (info.feasratio<0.98) 
    problem = 4; 
end

% Fix for cases not really explained in documentation of sedumi?
if (abs(info.feasratio+1)<0.1) & (pinf==0) &  (dinf==0)
    problem = 1; 
end
if (abs(info.feasratio+1)<0.1) & (pinf==0) &  (dinf==0) & (c'*y_s<-1e10)
    problem = 2; 
end

function [new_F_struc,K] = fix1Dqcone(F_struc,K); 

new_F_struc = F_struc(1:(K.l+K.f),:);
top = K.f + K.l + 1;
for i = 1:length(K.q)
    if K.q(i) == 2
      new_F_struc = [new_F_struc;F_struc(top,:);F_struc(top+1,:);F_struc(top,:)*0];
      K.q(i) = 3;
      top = top + 2;
    else
      new_F_struc = [new_F_struc;F_struc(top:top+K.q(i)-1,:)];
      top = top + K.q(i);
    end
end
new_F_struc = [new_F_struc;F_struc(top:end,:)];
