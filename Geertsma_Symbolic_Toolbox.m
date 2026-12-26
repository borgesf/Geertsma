function varargout = Geertsma_Symbolic_Toolbox(D, R, h, Delta_p, E, nu, K_mineral, Z, r, N_Layers)
% GEERTSMA_SYMBOLIC_TOOLBOX  Exterior solution using Symbolic Math Toolbox.
% [uz,ur,szz,srr,stt,trz] = Geertsma_Symbolic_Toolbox(D,R,h,dp,E,nu,Km,Z,r,N)
% D is the central depth. Use metres and Pa, dp = final minus initial.
% Z increases downwards and r outwards. Tension is positive. Each output
% has one row per Z and one column per r. N is a positive integer (default 1).
% Only exterior observations with strictly positive r are accepted.
% Use Geertsma_No_ToolBox on or near the axis. Do not substitute eps for 0.
% N sets the number of midpoint discs. It does not model interior stress.
%
% Author: Filipe Borges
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

%% 1 - Validate the exterior calculation
narginchk(9,10);
if nargin < 10
    N_Layers = 1;
end
assert(nargout <= 6, 'Request up to six outputs.');
validateattributes(D,{'double'},{'real','finite','scalar','positive'});
validateattributes(R,{'double'},{'real','finite','scalar','positive'});
validateattributes(h,{'double'},{'real','finite','scalar','positive'});
validateattributes(Delta_p,{'double'},{'real','finite','scalar'});
validateattributes(E,{'double'},{'real','finite','scalar','positive'});
validateattributes(nu,{'double'},{'real','finite','scalar','>=',0,'<',0.5});
validateattributes(K_mineral,{'double'},{'real','finite','scalar','positive'});
validateattributes(Z,{'double'},{'real','finite','vector','nonempty','nonnegative'});
validateattributes(r,{'double'},{'real','finite','vector','nonempty','nonnegative'});
assert(all(r(:)>0),'Geertsma:SymbolicAxis', ...
    'Use Geertsma_No_ToolBox on or near the axis.');
validateattributes(N_Layers,{'double'},{'real','finite','scalar','positive','integer'});
assert(D>h/2,'The entire reservoir must lie below the free surface.');
assert(~any(Z(:)>=D-h/2 & Z(:)<=D+h/2) || all(r(:)>R), ...
    'Geertsma:Exterior','Only exterior observations are supported.');

%% 2 - Elastic constants and layer amplitudes
G_fr = E/(2*(1+nu));
K_fr = E/(3*(1-2*nu));
Cm = (1+nu)*(1-2*nu)/(E*(1-nu));
assert(K_mineral >= K_fr,'Geertsma:Material', ...
    'Km must be at least the drained frame bulk modulus.');
alpha = 1-K_fr/K_mineral;
h_Layer = h/N_Layers;
K_Disp = alpha*Cm*R*h_Layer*Delta_p/2;
K_Stress = 2*G_fr*K_Disp;

u_Z = zeros(numel(Z),numel(r));
u_r = u_Z;
Sigma_Z = u_Z;
Sigma_r = u_Z;
Sigma_t = u_Z;
Tau_rz = u_Z;
if K_Disp == 0
    outputs = {u_Z,u_r,Sigma_Z,Sigma_r,Sigma_t,Tau_rz};
    varargout = outputs(1:nargout);
    return
end

%% 3 - Independent per-layer contributions
for kk = 1:N_Layers
    depth = D-h/2+(kk-0.5)*h_Layer;
    for ii = 1:numel(Z)
        z = Z(ii);
        qp = z+depth;
        qm = abs(z-depth);
        side = sign(z-depth);
        for jj = 1:numel(r)
            x = r(jj);
            assert(qm>0 || x~=R,'The disc rim is singular.');
            % Keep the original symbolic elliptical integral helpers.
            % Explicit double conversion keeps finite numeric outputs.
            i4p = double(f_Geertsma_I4(qp,x,R));
            i4m = double(f_Geertsma_I4(qm,x,R));
            i6p = double(f_Geertsma_I6(qp,x,R));
            i2p = double(f_Geertsma_I2(qp,x,R));
            i2m = double(f_Geertsma_I2(qm,x,R));
            vertical = side*double(f_Geertsma_I3(qm,x,R)) ...
                -(3-4*nu)*double(f_Geertsma_I3(qp,x,R))-2*z*i4p;
            radial = double(f_Geertsma_I1(qm,x,R)) ...
                +(3-4*nu)*double(f_Geertsma_I1(qp,x,R))-2*z*i2p;
            u_Z(ii,jj) = u_Z(ii,jj)+K_Disp*vertical;
            u_r(ii,jj) = u_r(ii,jj)+K_Disp*radial;
            Sigma_Z(ii,jj) = Sigma_Z(ii,jj)+K_Stress*(-i4m+i4p+2*z*i6p);
            Sigma_r(ii,jj) = Sigma_r(ii,jj)+K_Stress*(i4m+3*i4p-2*z*i6p-radial/x);
            Sigma_t(ii,jj) = Sigma_t(ii,jj)+K_Stress*(4*nu*i4p+radial/x);
            Tau_rz(ii,jj) = Tau_rz(ii,jj)+K_Stress*( ...
                -side*i2m-i2p+2*z*double(f_Geertsma_I7(qp,x,R)));
        end
    end
end
outputs = {u_Z,u_r,Sigma_Z,Sigma_r,Sigma_t,Tau_rz};
varargout = outputs(1:nargout);
end

%%%%%%%%%%%%%%%% AUXILIARY FUNCTIONS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% OBS: The way the elliptic integrals are defined in the book seems
% to demand  that we have a negative signal in the second argument
% of the elliptic integrals (compared to Matlab), but that
% wasn't actually necessary.

%% Auxiliary Function for I_1
function [I1] = f_Geertsma_I1(q, r, R)

m = 4 * R * r / (q^2 + (r + R)^2);

I1 = (2 / (pi * sqrt(m*r*R))) * ((1 - m / 2) * ellipticK(m) - ...
    ellipticE(m));

end

%% Auxiliary Function for I_2
function [I2] = f_Geertsma_I2(q, r, R)

m = 4 * R * r / (q^2 + (r + R)^2);

I2 = (q * sqrt(m) / (2 * pi * (r * R)^1.5)) * (((1 - m / 2) / (1 - m)) * ellipticE(m) - ...
    ellipticK(m));

end

%% Auxiliaty Function or I_3
function [I3] = f_Geertsma_I3(q, r, R)

m = 4 * R * r / (q^2 + (r + R)^2);
Beta = asin(q/sqrt(q^2+(R - r)^2));

I3 = -(q * sqrt(m) * ellipticK(m)) / (2 * pi * sqrt(r*R) * R) + ...
    0.5 * (sign(r-R) - sign(R-r)) * ...
    f_Heuman_Lambda(Beta, m) / (2 * R) + 0.5 * (1 / R) * (1 + sign(R-r));

end

%% Auxiliaty Function or I_4
function [I4] = f_Geertsma_I4(q, r, R)

m = 4 * R * r / (q^2 + (r + R)^2);

I4 = (m^1.5) * (R^2 - r^2 - q^2) * ellipticE(m) / (8 * pi * (r * R)^1.5 * R * (1 - m)) + ...
    sqrt(m) * ellipticF(pi/2, m) / (2 * pi * sqrt(r*R) * R);

end

%% Auxiliaty Function or I_6
function [I6] = f_Geertsma_I6(q, r, R)

m = 4 * R * r / (q^2 + (r + R)^2);

I6 = q * m^1.5 / (8 * pi * R * (1 - m) * (r * R)^1.5) * (3 * ellipticE(m) + ...
    m * (R^2 - r^2 - q^2) / (r * R) * ((1 - m / 2) / (1 - m) * ellipticE(m) - ...
    0.25 * ellipticK(m)));

end

%% Auxiliaty Function or I_7
function [I7] = f_Geertsma_I7(q, r, R)

m = 4 * R * r / (q^2 + (r + R)^2);

I7 = (-1 / q) * f_Geertsma_I2(q, r, R) + q^2 * m^1.5 / (8 * pi * (1 - m) * (r * R)^2.5) * ( ...
    ((1 - m + m^2) / (1 - m)) * ellipticE(m) - (1 - 0.5 * m) * ellipticK(m));

end

%% Auxiliaty Function for Heuman-Lambda Function

function [L] = f_Heuman_Lambda(Beta, m)

L = (2 / pi) * (ellipticE(m) * ellipticF(Beta, 1-m) + ...
    ellipticK(m) * ellipticE(Beta, 1-m) - ...
    ellipticK(m) * ellipticF(Beta, 1-m));

end

%%
