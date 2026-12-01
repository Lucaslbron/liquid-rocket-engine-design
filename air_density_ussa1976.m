function rho = air_density_ussa1976(h)
% AIR_DENSITY_USSA1976  1976 U.S. Standard Atmosphere air density rho(h).
%   rho = air_density_ussa1976(h) returns atmospheric density [kg/m^3]
%   at geometric altitude h [m] (scalar or array).
%
%   Uses exact piecewise geopotential layers from 0 to 86 km and
%   exponential decay above 86 km (where density is < 7e-6 kg/m^3).

    g0    = 9.80665;     % Standard sea-level gravity [m/s^2]
    RE    = 6371000.0;   % Mean Earth radius [m]
    R_air = 287.05287;   % Specific gas constant for dry air [J/(kg*K)]

    hb = [0.0, 11000.0, 20000.0, 32000.0, 47000.0, 51000.0, 71000.0, 86000.0];
    Lb = [-0.0065, 0.0, 0.0010, 0.0028, 0.0, -0.0028, -0.0020];
    Tb = [288.15, 216.65, 216.65, 228.65, 270.65, 270.65, 214.65];
    Pb = [101325.0, 22632.06, 5474.889, 868.0187, 110.9063, 66.93887, 3.956420];

    rho = zeros(size(h));
    for idx = 1:numel(h)
        h_val = max(0.0, h(idx));
        H = (RE * h_val) / (RE + h_val);  % Geopotential altitude [m]

        if H > 86000.0
            rho86 = 6.95788e-6;
            rho(idx) = rho86 * exp(-(H - 86000.0) / 5800.0);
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
            P = Pb(layer) * exp(-g0 * dH / (R_air * Tb(layer)));
        else
            P = Pb(layer) * (T / Tb(layer))^(-g0 / (R_air * Lb(layer)));
        end
        rho(idx) = P / (R_air * T);
    end
end
