function [P, rho] = atmosphere_ussa1976(h)
% ATMOSPHERE_USSA1976  1976 U.S. Standard Atmosphere pressure P [Pa] and density rho [kg/m^3].
%   [P, rho] = atmosphere_ussa1976(h) returns ambient pressure and density
%   at geometric altitude h [m] (scalar or array).

    g0    = 9.80665;     % Standard sea-level gravity [m/s^2]
    RE    = 6371000.0;   % Mean Earth radius [m]
    R_air = 287.05287;   % Specific gas constant for dry air [J/(kg*K)]

    hb = [0.0, 11000.0, 20000.0, 32000.0, 47000.0, 51000.0, 71000.0, 86000.0]; % Geopotential Base altitude [m]
    Lb = [-0.0065, 0.0, 0.0010, 0.0028, 0.0, -0.0028, -0.0020]; % Geopotential Base Altitude [K/m]
    Tb = [288.15, 216.65, 216.65, 228.65, 270.65, 270.65, 214.65]; % Base Temperature [K]
    Pb = [101325.0, 22632.06, 5474.889, 868.0187, 110.9063, 66.93887, 3.956420]; % Base Static Pressure [Pa]

    P   = zeros(size(h));
    rho = zeros(size(h));
    for idx = 1:numel(h)
        h_val = max(0.0, h(idx));
        H = (RE * h_val) / (RE + h_val); % Geometric altitude -> Geopotential Altitude

        if H > 86000.0
            decay    = exp(-(H - 86000.0) / 5800.0);
            P(idx)   = 0.37338 * decay;
            rho(idx) = 6.95788e-6 * decay;
            continue;
        end

        layer = 1;
        for k = 1:7
            if H >= hb(k) && H <= hb(k + 1)
                layer = k;
                break;
            end
        end

        dH = H - hb(layer);
        T  = Tb(layer) + Lb(layer) * dH;
        if abs(Lb(layer)) < 1e-12
            P_val = Pb(layer) * exp(-g0 * dH / (R_air * Tb(layer)));
        else
            P_val = Pb(layer) * (T / Tb(layer))^(-g0 / (R_air * Lb(layer)));
        end
        P(idx)   = P_val;
        rho(idx) = P_val / (R_air * T);
    end
end
