function new_x = monolist(x,dmax,dmin)
% MONOLIST Generate monomials
%
% y = MONOLIST(x,dmax,dmin)
%
% Returns the monomials [1 x(1) x(1)^2 ... x(1)^dmax(1) x(2) x(1)x(2)  etc...]
%
% >>sdpvar x y z
% >>sdisplay(monolist([x y z],4))
%
%  Input
%     x      : Vector with SDPVAR variables
%     dmax   : Maximum total degree, or individual degree limits
%              with maximum total degree max(dmax)
%     dmin   : Minimum total degree (default 0)
%
%  See also POLYNOMIAL, DEGREE

% Flatten
x = reshape(x,1,numel(x));
dmax = dmax(:).';
if ~isscalar(dmax) && numel(dmax)~=numel(x)
    error('Expected a scalar maximum degree or one limit per variable.');
end
if any(~isfinite(dmax) | dmax<0)
    error('Maximum degrees must be finite and nonnegative.');
end
% Half-Newton bases can have a non-integer upper limit.
dmax = floor(dmax);

if nargin == 3
    if ~isscalar(dmin) || dmin < 0 || dmin > max(dmax) || dmin~=fix(dmin)
        error('dmin must be a nonnegative integer scalar no larger than max(dmax).');
    end
elseif nargin == 2
    dmin = 0;
end

if islinear(x) && ~isa(x,'ncvar')
    uniform = all(dmax(1)==dmax);
    if uniform
        dmax = dmax(1);
        powers = monpowers(length(x),dmax);
    else
        powers = boundedPowers(dmax);
        dmax = max(dmax);
    end
   
    keep = sum(powers,2)>=dmin;
    powers = powers(keep,:);
    
    % Use fast method for x^alpha
    if isequal(getbase(x),[sparse(length(x),1) speye(length(x))])
        new_x = recovermonoms(powers,x);
        return
    end

    % Monolist on dense vectors is currently extremely slow, but also
    % needed in some applications (stability analysis using SOS) For
    % performance issue, the code below is hard-coded for special cases
    % FIX : Urgent, find underlying indexing...
    
    % Vectorize quadratic and quadrtic case
    if uniform && dmax==2 && length(x)>1
        V=x.'*[1 x];
        ind=funkyindicies(length(x));
        new_x = [1 V(ind(:)).'].';
        if dmin > 0
            new_x = new_x(keep);
        end
        return
    elseif uniform && length(x)==4 && dmax==6
        
         ind =[    1           2           3           4           5           6           7           8,

           9          10          11          12          13          14          15          16,

          17          18          19          20          21          22          23          24,

          25          26          27          28          29          30          31          32,

          33          34          49          50          51          52          86          53,

          54          55          89          56          57          91          58          92,

         126          59          60          61          95          62          63          97,

          64          98         132          65          66         100          67         101,


         135          68         102         136         170         185         186         187,

         188         222         256         189         190         191         225         259,


         192         193         227         261         194         228         262         296,

         330         364         195         196         197         231         265         198,

         199         233         267         200         234         268         302         336,

         370         201         202         236         270         203         237         271,

         305         339         373         204         238         272         306         340,

         374         408         442         476         510         525         526         527,

         528         562         596         630         529         530         531         565,


         599         633         532         533         567         601         635         534,


         568         602         636         670         704         738         772         806,


         840         535         536         537         571         605         639         538,

         539         573         607         641         540         574         608         642,

         676         710         744         778         812         846         541         542,

         576         610         644         543         577         611         645         679,

         713         747         781         815         849         544         578         612,


         646         680         714         748         782         816         850         884,


         918         952         986        1020        1054        1088        1122        1156,

        1190          0            0          0          0             0           0            0];
        ind = ind';
        ind = ind(find(ind));
        v=monolist(x,3);
        V=v(2:end)*v.';
        new_x = [1;V(ind(:))];
        if dmin > 0
            new_x = new_x(keep);
        end
        return
    elseif uniform && dmax==4 && length(x)>=1 && length(x)<=4
        v=monolist(x,2);
        V=v(2:end)*v.';

        % Cone to generate indicies
        %p = sdpvar(n,1);
        %v = monolist(p,2);
        %V = v(2:end)*v';V=V(:);
        %m = monolist(p,4)
        %ind = [];
        %for i = 2:length(m)
        % ind = [ind min(find(~any(V-m(i))))];
        %end

        switch length(x)
            case 1
                new_x = [1; V([1 2 4 6]')];
            case 2
                new_x = [1;V([1 2 3 4 5 8 9 10 15 18 19 20 25 30]')];
            case 3
                new_x=[1;V([1 2 3 4 5 6 7 8 9 13 14 15 24 16 17 26 18 27 36 40 41 42 51 60 43 44 53 62 45 54 63 72 81 90]')];
            case 4
                new_x=[1;V([    1     2     3     4     5     6     7     8     9    10    11    12    13    14    19    20    21    35    22    23    37    24    38    52    25    26    40    27    41    55    28    42 56    70    75    76    77    91   105    78    79    93   107    80    94   108   122   136  150    81    82    96   110    83    97   111   125   139   153    84    98   112   126   140  154   168   182   196   210]')];
        end
        if dmin > 0
            new_x = new_x(keep);
        end
        return
    end


    % Na, we have things like (c'x)^alpha
    % precalc x^p
    for i = 1:length(x)
        temp = x(i);
        precalc{i,1} = temp;
        for j = 2:max(powers(:,i))
            temp = temp*x(i);
            precalc{i,j} = temp;
        end
    end

    new_x = [];

    for i = 1:size(powers,1) % All monomials
        temp = 1;

        for j = 1:size(powers,2) % All variables
            if powers(i,j)>0
                temp = temp*precalc{j,powers(i,j)};
            end
        end
        new_x = [new_x temp];

    end

else

    if isscalar(dmax)
        dmax = repmat(dmax,1,numel(x));
    else
        dmax = dmax(:).';
    end

    % Keep limits tied to their original argument positions.
    new_x = 1;
    for j = 1:1:max(dmax)
        temp = new_x;
        for i = find(dmax>=j)
            temp = [temp x(i)*new_x];
        end
        new_x = fliplr(unique(temp));
    end
    if dmin > 0
        new_x = new_x(degree(new_x,[],1)>=dmin);
    end
end
new_x = reshape(new_x(:),length(new_x),1);

function powers = boundedPowers(limits)
% Introduce one variable at a time, keeping only admissible powers.
% Generating the entire unrestricted simplex first can be prohibitive.
total = max(limits);
powers = zeros(1,numel(limits));
for i = find(limits)
    degrees = sum(powers,2);
    blocks = cell(1,limits(i)+1);
    blocks{1} = powers;
    for j = 1:limits(i)
        next = powers(degrees<=total-j,:);
        next(:,i) = j;
        blocks{j+1} = next;
    end
    powers = vertcat(blocks{:});
end
% Match the degree and variable order used by monpowers.
[~,order] = sortrows([sum(powers,2) fliplr(powers)]);
powers = powers(order,:);

function ind = funkyindicies(n)

M=reshape(1:n*(n+1),n,n+1);
ind = M(:,1)';
for i = 1:n
    ind = [ind M(i,2:i+1)];
end


