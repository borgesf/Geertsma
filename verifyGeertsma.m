function verifyGeertsma(mode)
% VERIFYGEERTSMA  Check the current folder's exterior solver against fixed data.
% verifyGeertsma()            runs base MATLAB only.
% verifyGeertsma('symbolic')  separately checks the Symbolic Math Toolbox solver.
% A missing toolbox prints SKIP. Other errors propagate and prevent PASS.
narginchk(0,1);
if nargin == 0, mode = 'numeric'; end
root = fileparts(mfilename('fullpath'));
assert(strcmp(root,pwd),'Run from the folder containing verifyGeertsma.m.');
if isequal(mode,'numeric')
    name = 'Geertsma_No_ToolBox';
    numeric = true;
elseif isequal(mode,'symbolic')
    name = 'Geertsma_Symbolic_Toolbox';
    numeric = false;
else
    error('Geertsma:Mode','Choose ''numeric'' or ''symbolic''.');
end
assert(strcmp(which(name),fullfile(root,[name '.m'])), ...
    'Geertsma:Shadow','Expected the local copy of %s.',name);
if numeric
    solve = @Geertsma_No_ToolBox;
else
    if isempty(ver('symbolic'))
        disp('SKIP | Geertsma symbolic | Symbolic Math Toolbox not installed');
        return
    end
    prefix = [matlabroot filesep];
    for f = {'ellipticK','ellipticE','ellipticF'}
        location = which(f{1});
        trusted = startsWith(location,prefix) || startsWith(location,['built-in (' prefix]);
        assert(trusted,'Geertsma:Toolbox', ...
            'Cannot verify the MathWorks function %s. Check its location.',f{1});
    end
    solve = @Geertsma_Symbolic_Toolbox;
end

% The first 12 rows use independent displacement and stress references.
data = offAxisCases();
if numeric, data = [data; axisCases()]; end
n = size(data,1);
assert(n == 12+20*numeric && size(data,2) == 16 && all(isfinite(data(:))));
for k = 1:n
    args = num2cell(data(k,1:10));
    out = cell(1,6);
    [out{:}] = solve(args{:});
    assert(all(cellfun(@isscalar,out)),'Expected six scalars in row %d.',k);
    actual = [out{:}];
    ref = data(k,11:16);
    if k <= 12
        tol = [1e-8 1e-8 .02 .02 .02 .02] + 2e-7*abs(ref);
    else
        % No absolute floor. Tiny radial and shear signals must survive.
        tol = 2e-9*abs(ref);
    end
    assert(isa(actual,'double') && isreal(actual) && all(isfinite(actual)), ...
        'Geertsma:Invalid','Nonfinite or invalid output in row %d.',k);
    bad = find(abs(actual-ref) > tol,1);
    if ~isempty(bad)
        error('Geertsma:Reference', ...
            '%s row %d field %d returned %.17g. Expected %.17g within %.3g.', ...
            mode,k,bad,actual(bad),ref(bad),tol(bad));
    end
    if data(k,4) == 0 || data(k,7) == data(k,5)/(3*(1-2*data(k,6)))
        assert(all(actual == 0),'Zero loading or coupling failed in row %d.',k);
    end
end
checkGrid(solve);
checkDomain(solve,numeric);
fprintf('PASS | Geertsma %s | %d reference rows x 6 fields | grid, layers, outputs, domain\n',mode,n);
end

function checkGrid(solve)
% Row depths and column radii must still give depth-by-radius matrices.
tail = {10e6,2e9,.25,37e9,[0 100 700],[250;750]};
one = cell(1,6);
implicit = one;
top = one;
bottom = one;
two = one;
[one{:}] = solve(500,500,10,tail{:},1);
[implicit{:}] = solve(500,500,10,tail{:});
[top{:}] = solve(497.5,500,5,tail{:},1);
[bottom{:}] = solve(502.5,500,5,tail{:},1);
[two{:}] = solve(500,500,10,tail{:},2);
for j = 1:6
    assert(isequal(size(one{j}),[3 2]) && isreal(one{j}) && all(isfinite(one{j}(:))));
    assert(isequal(one{j},implicit{j}),'Default N must be 1.');
    assert(isequal(size(two{j}),[3 2]) && isreal(two{j}) && all(isfinite(two{j}(:))));
    residual = two{j}-top{j}-bottom{j};
    assert(max(abs(residual(:))) <= 5e-13*max(1,max(abs(two{j}(:)))), ...
        'Layer superposition failed in field %d.',j);
end
for count = 1:6
    values = cell(1,count);
    [values{:}] = solve(500,500,10,10e6,2e9,.25,37e9,100,250,1);
    for j = 1:count
        assert(isequal(values{j},one{j}(2,1)),'Incorrect output order or grid orientation.');
    end
end
end

function checkDomain(solve,numeric)
m = {500,500,10,10e6,2e9,.25,37e9};
reject(solve,{500,500,10,10e6,2e9,.25,1e9,100,250},'Geertsma:Material');
if numeric
    % One expected Geertsma:SheetMask warning for the nine excluded points.
    v = cell(1,6);
    [v{:}] = solve(m{:},[0 495 500 505 900],[0;250;500;750]);
    mask = false(5,4);
    mask(2:4,1:3) = true;
    for j = 1:6
        assert(isequal(isnan(v{j}),mask) && all(isfinite(v{j}(~mask))), ...
            'Unexpected exterior mask in field %d.',j);
    end
    assert(all(v{3}(1,:) == 0) && all(v{6}(1,:) == 0),'Surface traction failed.');
    assert(all(v{2}([1 5],1) == 0) && all(v{6}([1 5],1) == 0));
    assert(isequal(v{4}([1 5],1),v{5}([1 5],1)),'Axis symmetry failed.');
    [v{:}] = solve(500,500,10,0,2e9,.25,37e9,495,500);
    assert(isequal([v{:}],zeros(1,6)),'Zero pressure must give zeros at the rim.');
else
    reject(solve,{m{:},100,0},'Geertsma:SymbolicAxis');
    reject(solve,{m{:},500,250},'Geertsma:Exterior');
    reject(solve,{m{:},495,500},'Geertsma:Exterior');
    reject(solve,{m{:},[100 505],[250 750]},'Geertsma:Exterior');
end
end

function reject(solve,args,id)
try
    solve(args{:});
catch err
    if strcmp(err.identifier,id)
        return
    end
    rethrow(err)
end
error('Geertsma:Guard','Expected rejection with identifier %s.',id);
end

function data = offAxisCases()
% D R h dp E nu Km Z r N | uz ur szz srr stt trz, SI.
% Bessel displacements and finite-difference stresses. The z=0 row
% uses a one-sided derivative and has small traction residuals in Pa.
data = [
    500 500 10 10000000 2000000000 0.25 37000000000 100 250 1 ...
        -0.016828069178208956 0.0039667350729700596 -3980.728779369745 36043.15044315851 39749.485999707664 9410.510671617467;
    500 500 10 10000000 2000000000 0.25 37000000000 300 600 1 ...
        -0.009152306278126068 0.006948241500402756 8969.577227191938 -11290.721265102555 22580.518991864865 35392.50287527135;
    500 500 10 10000000 2000000000 0.25 37000000000 700 250 1 ...
        0.005564567754373411 0.0038381767920033193 -39840.090715348306 28637.727119476673 27904.823437058643 -14935.331131803176;
    500 500 10 10000000 2000000000 0.25 37000000000 900 1200 1 ...
        -0.001119097611615391 0.0014268708523928887 2013.043726553101 -1874.666142011164 2412.7124834569654 -866.6398710471813;
    500 500 10 10000000 2000000000 0.25 37000000000 150 900 1 ...
        -0.004006214158367461 0.004832463785815334 1765.5271277283068 -6918.8673867571315 9450.473348165759 4304.282918837776;
    500 500 10 -10000000 2000000000 0.25 37000000000 100 250 1 ...
        0.016828069178208956 -0.0039667350729700596 3980.728779369745 -36043.15044315851 -39749.485999707664 -9410.510671617467;
    500 500 10 0 2000000000 0.25 37000000000 100 250 1 ...
        0 0 0 0 0 0;
    500 500 10 10000000 2000000000 0.25 1333333333.3333333 100 250 1 ...
        0 0 0 0 0 0;
    500 500 10 10000000 2000000000 0.25 37000000000 100 250 2 ...
        -0.016828461565527718 0.003966853809523893 -3980.9515314953896 36044.46054466856 39750.707729484435 9410.622052574008;
    500 500 10 -10000000 2000000000 0.25 37000000000 100 250 2 ...
        0.016828461565527718 -0.003966853809523893 3980.9515314953896 -36044.46054466856 -39750.707729484435 -9410.622052574008;
    500 500 10 10000000 2000000000 0.25 37000000000 10 250 1 ...
        -0.015817144935576646 0.004793611154059458 -44.23398834470572 44554.58005953288 49476.4757502727 1078.7925913691154;
    500 500 10 10000000 2000000000 0.25 37000000000 0 250 1 ...
        -0.015697738783098197 0.004938950131268514 5.209799201111309e-05 45937.41187683487 50995.95403238133 7.875644580934704e-06;
];
end

function data = axisCases()
% Same columns. Analytic axis limits and independent Bessel quadrature.
% The tiny positive radii are cancellation tests for the numeric solver.
data = [
    500 500 10 -10000000 2000000000 0.25 37000000000 170 0 1 ...
        0.019917287757584824 0 10168.8805273969 -39455.822759815666 -39455.822759815666 0;
    500 500 10 -10000000 2000000000 0.25 37000000000 170 2.220446049250313e-16 1 ...
        0.0199172877575848 -3.567600348665206e-21 10168.880527396897 -39455.82275981562 -39455.82275981563 -1.1978338876902251e-14;
    500 500 10 -10000000 2000000000 0.25 37000000000 170 1e-06 1 ...
        0.0199172877575848 -1.606704360085547e-11 10168.880527396897 -39455.82275981562 -39455.82275981563 -5.394564250253448e-05;
    500 500 10 -10000000 2000000000 0.25 37000000000 170 0.001 1 ...
        0.019917287757549404 -1.6067043600844586e-08 10168.880527425124 -39455.822759730756 -39455.822759765586 -0.053945642502621474;
    500 500 10 -10000000 2000000000 0.25 37000000000 170 1 1 ...
        0.019917252365137958 -1.6067032716720538e-05 10168.90875165759 -39455.73788829899 -39455.77271760143 -53.94572949267013;
    500 500 10 -10000000 2000000000 0.25 37000000000 170 199.0535852767486 1 ...
        0.01851557420525198 -0.0031051737666981435 10865.739044097058 -35824.16202923459 -37438.98115447863 -11312.693126735601;
    180 100 40 4000000 8000000000 0.34 51000000000 146 0 5 ...
        -0.004508015492720194 0 -244562.37427435064 144344.7916548664 144344.7916548664 0;
    180 100 40 4000000 8000000000 0.34 51000000000 146 0.01 5 ...
        -0.004508015481430208 2.2302346258569825e-07 -244562.37528914996 144344.79235217892 144344.79186998846 12.563375217356663;
    70 290 112 -8000000 8000000000 0.19 37000000000 7 0 5 ...
        0.11306526387161685 0 -2150.5918841934613 -2219414.793060113 -2219414.793060113 0;
    70 290 112 -8000000 8000000000 0.19 37000000000 7 0.029 5 ...
        0.11306526366188478 -6.515275481056646e-06 -2150.5919164072257 -2219414.806847968 -2219414.799849823 8.769721852170811;
    830 1100 48 5000000 12000000000 0.45 70000000000 789.2 0 5 ...
        -0.0016100873894455447 0 -3953.56822936756 6351.957680221486 6351.957680221486 0;
    830 1100 48 5000000 12000000000 0.45 70000000000 789.2 0.11 5 ...
        -0.0016100873866438134 4.833292249637735e-08 -3953.568322366453 6351.957720125163 6351.957683141678 0.19014761573778757;
    1000 250 100 2000000 2000000000 0 20000000000 915 0 5 ...
        -0.03499960554396431 0 -322192.3742680022 162775.83748664628 162775.83748664628 0;
    1000 250 100 2000000 2000000000 0 20000000000 915 0.025 5 ...
        -0.03499960545543679 2.0346979720146634e-06 -322192.37536776596 162775.8383102269 162775.83776117314 14.099665444790732;
    500 500 10 -10000000 2000000000 0.25 37000000000 480 0 2 ...
        0.027287066192826868 0 44008.84038895941 -37085.629598904285 -37085.629598904285 0;
    500 500 10 -10000000 2000000000 0.25 37000000000 480 2.220446049250313e-16 2 ...
        0.02728706619282684 -4.309489686928681e-21 44008.84038895931 -37085.62959890425 -37085.62959890424 -4.8070590672618715e-15;
    500 500 10 -10000000 2000000000 0.25 37000000000 480 1e-07 16 ...
        0.027287122112728872 -1.9407952913681563e-12 44007.8615589448 -37085.25391683593 -37085.25391683593 -2.164880420524947e-06;
    500 500 10 -10000000 2000000000 0.25 37000000000 521 0 5 ...
        -0.011586041665834611 0 45122.6163251817 -36229.64588339805 -36229.64588339805 0;
    500 500 10 -10000000 2000000000 0.25 37000000000 521 2.220446049250313e-16 16 ...
        -0.011586036975370811 -4.2691196382621254e-21 45122.475328157794 -36229.58985615367 -36229.58985615369 -1.2245346940343646e-15;
    500 500 10 -10000000 2000000000 0.25 37000000000 521 2 16 ...
        -0.011586068163758649 -3.845306812153679e-05 45123.412872671644 -36230.16792378429 -36229.75688431495 -11.028955122923373;
];
end
