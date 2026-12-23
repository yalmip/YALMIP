function F = constraint(X,quantifier,Y)
% Internal class for constraint list

superiorto('sdpvar');
superiorto('double');
superiorto('logical');

% Evaluate
switch quantifier
    case '>'
        Z = X - Y;      
    case '>='
        Z = X - Y;     
    case '<'
        Z = Y - X;      
    case '<='
        Z = Y - X;
    case '=='
        Z = Y - X;      
    otherwise
        error('Quantifier not supported')
end

if isa(Z,'double')
    
    % The symbolic parts may have cancelled. Apply the same symmetry
    % criterion to the remaining constant matrix.
    if ndims(Z)==2 && size(Z,1)>1 && size(Z,1)==size(Z,2) && ~isequal(quantifier,'==') && ...
            isSymmetricBasis(Z(:),size(Z,1),true,false)
        checkSDP = 1;
    else
        checkSDP = 0;
    end
    
    if checkSDP
        if min(eig(Z))>=0
            warning('Inequality constraint evaluated to trivial true.')
            F = [];
            return
        else
            error('Inequality constraint evaluated to trivial false (no decision variable in constraint)')            
        end
    else
        Z = Z(:);
        switch quantifier
            case '=='
                if all(Z==0)
                    warning('Equality constraint evaluated to trivial true.')
                    F = [];
                    return
                else
                    error('Equality constraint evaluated to trivial false (no decision variable in constraint)')
                end
            case {'<=','>='}
                if all(Z>=0)
                    warning('Inequality constraint evaluated to trivial true.')
                    F = [];
                    return
                else
                    error('Inequality constraint evaluated to trivial false (no decision variable in constraint)')
                end
            case {'<','>'}
                if all(Z>0)
                    warning('Inequality constraint evaluated to trivial true.')
                    F = [];
                    return
                else
                    error('Inequality constraint evaluated to trivial false (no decision variable in constraint)')
                end
        end
    end
end

switch quantifier
    case {'>','<'}
        F.strict(1) = 1;
    case {'>=','<=','=='}
        F.strict(1) = 0;
    otherwise
        error('Quantifier not supported')
end
if isa(Z,'sdpvar')
    if ~isequal(quantifier,'==') && issquare(Z)
        if ~ishermitian(Z)
            warning('YALMIP:SuspectNonSymmetry','Suspect non-symmetry in square constaint <a href="yalmip.github.io/inside/debuggingnonsymmetricsquare">(Learn more)</a> ')            
        end
    end
elseif isa(Z,'ndsdpvar')
    % Keep the original operands for later links in the chain.
    Z = sdpvar(Z);
end
F.List={X,quantifier,Y};
F.Evaluated{1} = Z;
F.ConstraintID = yalmip('ConstraintID');
F.tag{1} = '';
F = class(F,'constraint');
