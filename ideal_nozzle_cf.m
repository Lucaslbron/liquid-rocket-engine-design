function [CF, eps] = ideal_nozzle_cf(k, Pc, Pe)
% IDEAL_NOZZLE_CF  Ideal thrust coefficient CF and area ratio Ae/At for optimum expansion (pe = pa).
%   Theory: Sutton, Biblarz, & Morehart, Rocket Propulsion Elements, 10th Ed., Chapter 3.
%
%   Inputs:
%       k   - Effective specific heat ratio [-]
%       Pc  - Chamber stagnation pressure [Pa]
%       Pe  - Nozzle exit / ambient pressure [Pa]
%
%   Outputs:
%       CF  - Ideal optimum-expansion thrust coefficient [-]
%       eps - Ideal nozzle expansion area ratio Ae / At [-]

    pr = Pe / Pc;

    term1 = (2.0 * k^2) / (k - 1.0);
    term2 = (2.0 / (k + 1.0))^((k + 1.0) / (k - 1.0));
    term3 = 1.0 - pr^((k - 1.0) / k);
    CF    = sqrt(term1 * term2 * term3);

    num = (2.0 / (k + 1.0))^(1.0 / (k - 1.0));
    den = pr^(1.0 / k) * sqrt(((k + 1.0) / (k - 1.0)) * (1.0 - pr^((k - 1.0) / k)));
    eps = num / den;
end
