require_relative "vallado_astrolib"

a = Vallado::AstroLib
r = [7000.0, 0.0, 0.0]
v = [0.0, 7.546049108166282, 1.0]

pval, sma, ecc, incl, raan, argp, nu, = a.rv2coe(r, v)
raise "rv2coe failed" unless pval > 0.0 && sma > 0.0 && ecc >= 0.0 && incl > 0.0

r2, v2 = a.coe2rv(pval, ecc, incl, raan, argp, nu, 0.0, 0.0, 0.0)
raise "coe2rv failed" unless (r2[0] - 7000.0).abs < 1e-6 && (v2[1] - v[1]).abs < 1e-8

lst, gst = a.lstime(0.0, 2451545.0)
raise "lstime failed" unless (lst - gst).abs < 1e-12

puts "astrolib ruby smoke ok"
