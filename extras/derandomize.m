function Fderandomized = derandomize(F)

chanceDeclarations = find(is(F,'chance'));
randomDeclarations = find(is(F,'random'));
if isempty(randomDeclarations)
    error('Cannot derandomize, cannot find declaration of random variables');
end

keep = ones(length(F),1);
keep(randomDeclarations)=0;
keep(chanceDeclarations)=0;
randomVariables = extractRandomDefinitions(F(randomDeclarations));
groupedChanceConstraints = groupchanceconstraints(F);

Fderandomized = deriveChanceModel(groupedChanceConstraints,randomVariables);

Fderandomized = Fderandomized + F(find(keep));


function Fderandomized = deriveChanceModel(groupedChanceConstraints,randomVariables);

Fderandomized = [];
for ic = 1:length(groupedChanceConstraints)
    if length(groupedChanceConstraints{ic})>1
        error('Joint chance still not supported');
    end
    if ~is(groupedChanceConstraints{ic},'elementwise')
        error('Only elementwise chance constraints supported')
    end
    X = sdpvar(groupedChanceConstraints{ic});
    if length(X)>1
        error('Only single elementwise chance constraints supported')
    end
    
    % OK, simple linear inequality
    allVars = depends(X);
    wVars = [];for j = 1:length(randomVariables);wVars = [wVars getvariables(randomVariables{j}.variables)];end
    xVars = setdiff(allVars,wVars);
    x = recover(xVars);
    w = recover(wVars);
    
    b = [];
    A = [];
    % Some pre-calc
    xw = [x;w];
    xind = find(ismembc(getvariables(xw),getvariables(x)));
    wind = find(ismembc(getvariables(xw),getvariables(w)));
    [Qs,cs,fs,dummy,nonquadratic] = vecquaddecomp(X,xw);
    c_wTbase = [];
    AAA = [];
    ccc = [];
    for i = 1:length(X)
        Q = Qs{i};
        c = cs{i};
        f = fs{i};
        if nonquadratic
            error('Constraints can be at most quadratic, with the linear term uncertain');
        end
        Q_ww = Q(wind,wind);
        Q_xw = Q(xind,wind);
        Q_xx = Q(xind,xind);
        c_x = c(xind);
        c_w = c(wind);
        
        %b = [b;f + c_w'*w];
        %A = [A;-c_x'-w'*2*Q_xw'];
        % A = [A -c_x-2*Q_xw*w];
        AAA = [AAA;sparse(-2*Q_xw)];
        ccc = [ccc;-sparse(c_x)];
        b = [b;f];
        c_wTbase = [c_wTbase;c_w'];
    end
   % b = b + c_wTbase*w; 
   % A = reshape(ccc + AAA*w,size(c_x,1),[]);
 
   
   j = 1;
   confidencelevel = struct(groupedChanceConstraints{ic}).clauses{1}.confidencelevel;
   distribution = randomVariables{j}.distribution;
   if isequal(distribution.name,@random)
       % UNCERTAIN stores 'normal' as the first RANDOM argument. Its
       % spread is a standard deviation, unlike the legacy covariance.
       args = distribution.parameters;
       if numel(randomVariables)~=1 || numel(wVars)~=1 || numel(args)~=3 || ...
               ~strcmpi(args{1},'normal') || ~ismember(wVars,allVars) || nnz(Q_ww)
           error('YALMIP:UnsupportedChanceModel', ...
               'Expected a single scalar normal variable entering affinely.');
       end
       mu = args{2};
       sigma = args{3};
       validateattributes(mu,{'numeric'},{'real','finite','scalar'});
       validateattributes(sigma,{'numeric'},{'real','finite','scalar','nonnegative'});
       validateattributes(confidencelevel,{'numeric'},{'scalar','>',0,'<',1});
       % X >= 0 has probability at least p iff E[X] >= Phi^-1(p)*std(X).
       coefficient = c_wTbase';
       if ~isempty(x)
           coefficient = coefficient - AAA'*x;
       end
       gamma = -sqrt(2)*erfcinv(2*confidencelevel);
       Fderandomized = [Fderandomized, replace(X,w,mu) >= gamma*sigma*abs(coefficient)];
       continue
   end
   
   switch randomVariables{j}.distribution.name
       case 'normal'
           theMean    = randomVariables{j}.distribution.parameters{1};
           covariance = randomVariables{j}.distribution.parameters{2};
           gamma = icdf('normal',confidencelevel,0,1);
           if isa(covariance,'sdpvar')
               error('Covariance cannot be an SDPVAR in normal distribution. Maybe you meant to use factorized covariance in ''normalf''');
           end
           Fderandomized = [Fderandomized, b + c_wTbase*theMean - (ccc + AAA*theMean)'*x >= gamma*norm(chol(covariance)*(AAA'*x+c_wTbase'))];
       case 'normalf'
           theMean    = randomVariables{j}.distribution.parameters{1};
           covariance = randomVariables{j}.distribution.parameters{2};
           gamma = icdf('normal',confidencelevel,0,1);           
           Fderandomized = [Fderandomized, b + c_wTbase*theMean - (ccc + AAA*theMean)'*x >= gamma*norm(covariance*(AAA'*x+c_wTbase'))];
       otherwise
           error('Distribution not supported');
   end
   
    
    
    
    
end
