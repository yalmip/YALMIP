function [x,F] = normalizeLogicOperand(x)
% Logical array comparisons pair entries in column-major order.
F = [];
if isa(x,'lmi')
    if ~islinear(x)
        % Linearize the product before deriving bounds and testing which
        % rows have a discrete gap. Keep each constraint's original type.
        for i = 1:length(x)
            if is(x(i),'elementwise') || is(x(i),'equality')
                [f,G] = linearizeProducts(sdpvar(x(i)));
                if ~isempty(G)
                    F = [F,G];
                    if is(x(i),'equality')
                        x(i) = (f(:)==0);
                    else
                        x(i) = (f(:)>=0);
                    end
                end
            end
        end
    end
elseif isa(x,'sdpvar')
    if numel(x)~=1
        x = x(:);
    end
    if ~is(x,'linear')
        [x,F] = linearizeProducts(x);
    end
end

function [f,F] = linearizeProducts(f)
F = [];
ids = getvariables(f);
[~,type] = yalmip('monomtable');
vars = recover(ids);
for k = reshape(find(type(ids)~=0),1,[])
    [truth,G] = binaryEqualityIndicator(vars(k)-1);
    if ~isempty(truth)
        if isempty(G)
            % A positive power of a single binary equals that binary.
            % Keep an explicit variable if the row also contains its base.
            v = binvar(1);
            G = (v==truth);
            truth = v;
        end
        vars(k) = truth;
        F = [F,G];
        % These indicators were introduced after setupBounds.
        id = getvariables(truth);
        yalmip('setbounds',id,0,1);
        yalmip('settempbinvariables',[yalmip('tempbinvariables') id]);
    end
end
if ~isempty(F)
    B = getbase(f);
    f = B(:,1)+B(:,2:end)*vars;
end
