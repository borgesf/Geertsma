function varargout = Geertsma_No_ToolBox(D,R,h,Delta_p,E,nu,K_mineral,Z,r,N_Layers)
% GEERTSMA_NO_TOOLBOX  Exterior displacements and stresses from midpoint discs.
% [uz,ur,szz,srr,stt,trz] = Geertsma_No_ToolBox(D,R,h,dp,E,nu,Km,Z,r,N)
% D is the central depth. Use metres and Pa, dp = final minus initial.
% Z increases downwards and r outwards. Tension is positive. The outputs
% contain one row per Z and one column per r. Both vectors may include 0.
% A positive integer N defaults to 1. Each disc has thickness weight h/N.
% Loaded points on or in the cylinder receive six NaNs and a warning.
% Do not interpolate over this mask. Zero pressure or coupling gives zeros.
% The angular integral is regular at r = 0. No toolbox is required.
%
% References
%   Fjær, E., et al., 2008, Petroleum Related Rock Mechanics, Appendix D5.
%   Geertsma, J., 1973, A basic theory of subsidence due to reservoir
%   compaction, the homogeneous case.
% Acknowledgments
%   Rodrigo Link, Filipe Leão
%
% Copyright (c) 2018, Filipe Borges
% All rights reserved.
%
% Redistribution and use in source and binary forms, with or without
% modification, are permitted provided that the following conditions are met:
%     * Redistributions of source code must retain the above copyright
%       notice, this list of conditions and the following disclaimer.
%     * Redistributions in binary form must reproduce the above copyright
%       notice, this list of conditions and the following disclaimer in the
%       documentation and/or other materials provided with the distribution.
%     * Neither the name of the <organization> nor the
%       names of its contributors may be used to endorse or promote products
%       derived from this software without specific prior written permission.
%
% THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
% ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
% WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
% DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER  BE LIABLE FOR ANY
% DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
% (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
% LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
% ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
% (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
% SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

narginchk(9,10);
nargoutchk(0,6);
if nargin < 10, N_Layers = 1; end
out = geertsma_core(D,R,h,Delta_p,E,nu,K_mineral,Z,r,N_Layers);
varargout = out(1:nargout);
end

function out = geertsma_core(D,R,h,dp,E,nu,Km,Z,r,N)
% The quadrature uses dimensionless coordinates. For each disc the
% displacement factor is beta*h/(2*N) and the stress factor is 2*G/R
% times that value. Sum radial terms locally before accumulating layers.
positive = {'real','scalar','finite','positive'};
validateattributes(D,{'double'},positive);
validateattributes(R,{'double'},positive);
validateattributes(h,{'double'},positive);
validateattributes(E,{'double'},positive);
validateattributes(Km,{'double'},positive);
validateattributes(dp,{'double'},{'real','scalar','finite'});
validateattributes(nu,{'double'},{'real','scalar','finite','>=',0,'<',0.5});
validateattributes(N,{'double'},{'real','scalar','finite','integer','positive'});
coords = {'real','finite','vector','nonempty','nonnegative'};
validateattributes(Z,{'double'},coords);
validateattributes(r,{'double'},coords);
a = D-h/2;
b = D+h/2;
if ~(a > 0 && a < D && D < b && isfinite(b))
    error('Geertsma:Depth','Require distinct, positive, finite top and bottom depths.');
end
G = E/(2*(1+nu));
alpha = 1 - (E/(3*(1-2*nu)))/Km;
if alpha < 0
    error('Geertsma:Material','Km must be at least the drained frame bulk modulus.');
end
beta = alpha*dp*((1+nu)*(1-2*nu)/(E*(1-nu)));
c = 3-4*nu;
field = zeros(numel(Z),numel(r),6);
if dp == 0 || alpha == 0
    out = split_fields(field);
    return
end
if ~isfinite(beta) || beta == 0
    error('Geertsma:Scale','Unresolvable nonzero loading in double precision.');
end
nmasked = 0;
if (N > flintmax || (N > 1 && (h/N < eps(b) || a+h/(2*N) == a)))
    error('Geertsma:Layers','Sheet positions are unresolved in double precision.');
end
for ii = 1:numel(Z)
    z = Z(ii);
    y = z/R;
    onEnd = z == a || z == b;
    between = z > a && z < b;
    for jj = 1:numel(r)
        radius = r(jj);
        x = radius/R;
        gap = (R-radius)/R;
        if (between || onEnd) && radius <= R
            field(ii,jj,:) = NaN;
            nmasked = nmasked+1;
            continue
        end
        f = zeros(1,6);
        for k = 1:N
            d = D + (k-(N+1)/2)*(h/N);
            f = f + sheet(y,x,gap,(z-d)/R,(z+d)/R,c,nu);
        end
        f(1:2) = (beta*h/(2*N))*f(1:2);
        f(3:6) = (G*beta*(h/R)/N)*f(3:6);
        if ~all(isfinite(f))
            error('Geertsma:Scale','Unresolved geometric or material scale in double precision.');
        end
        if radius == 0
            f(2) = 0;
            f(6) = 0;
            f(4) = f(5);
        end
        if z == 0
            f([3,6]) = 0;
        end
        field(ii,jj,:) = reshape(f,[1 1 6]);
    end
end
if nmasked > 0
    warning('Geertsma:SheetMask', ...
        '%d locations masked. Do not interpolate across them.',nmasked);
end
out = split_fields(field);
end

function out = split_fields(field)
out = cell(1,6);
for j = 1:6, out{j} = field(:,:,j); end
end

function f = sheet(y,x,gap,t,p,c,nu)
% F1/x, F2/x and F7/x have regular, even angular integrands at x=0.
q = abs(t);
sg = sign(t);
[w,rho2,B,S] = angles(x,gap,q);
M = sqrt(rho2+q*q);
P = sqrt(rho2+p*p);
f3m = B./(M.*(M+q));
f3p = B./(P.*(P+p));
f4m = B./M.^3;
f4p = B./P.^3;
f6p = 3*p*B./P.^5;
f2m = 3*q*S./M.^5;
f2p = 3*p*S./P.^5;
f7p = 3*S.*(4*p*p-rho2)./P.^7;
V = sg*f3m - c*f3p - 2*y*f4p;
W = S./M.^3 + c*S./P.^3 - 2*y*f2p;
f = [w*V, x*(w*W), w*(-f4m+f4p+2*y*f6p), ...
    w*(f4m+3*f4p-2*y*f6p-W), w*(4*nu*f4p+W), ...
    x*(w*(-sg*f2m-f2p+2*y*f7p))];
end

function [w,rho2,B,S] = angles(x,gap,qmin)
% Normalised angular mean on [0,pi]. Axis degenerates to analytic constants.
if x == 0
    w = 1; rho2 = 1; B = 1; S = 0.5;
    return
end
persistent nodes wt
if isempty(nodes)
    % Golub-Welsch quadrature, once per session. No optional toolbox.
    k = (1:23)';
    v = k./sqrt(4*k.^2-1);
    [A,T] = eig(diag(v,1)+diag(v,-1));
    [t,j] = sort(diag(T));
    nodes = (t+1)/2;
    wt = A(1,j).^2;
    wt = wt/sum(wt);
end
scale = hypot(gap,qmin)/sqrt(x);
if ~isfinite(scale) || scale <= 0
    error('Geertsma:Scale','Unresolved angular scale.');
end
n = max(0,ceil(log2(pi)-log2(scale)));
cuts = [0 2.^(-n:0)];
width = diff(cuts);
theta = pi*reshape(bsxfun(@plus,nodes*width,cuts(1:end-1)),[],1);
w = reshape(wt'*width,1,[]);
t = 2*x*sin(theta/2).^2;
rho2 = gap*gap+2*t;
B = gap+t;
S = sin(theta).^2;
end
