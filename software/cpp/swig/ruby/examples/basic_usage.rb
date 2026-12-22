require "tmpdir"

ROOT = File.expand_path("..", __dir__)
CPP_ROOT = File.expand_path("../..", ROOT)
VALLADO_ROOT = File.expand_path("../..", CPP_ROOT)

require_relative "../sgp4/vallado_sgp4"
require_relative "../mathtimelib/vallado_mathtimelib"
require_relative "../astrolib/vallado_astrolib"
require_relative "../msis/vallado_msis"
require_relative "../dtm/vallado_dtm"

puts "MathTimeLib"
m = Vallado::MathTimeLib
puts "  mag([3,4,0]) = #{m.mag([3.0, 4.0, 0.0])}"
puts "  cross(x,y) = #{m.cross([1, 0, 0], [0, 1, 0]).inspect}"

puts "\nAstroLib"
a = Vallado::AstroLib
r = [7000.0, 0.0, 0.0]
v = [0.0, 7.546049108166282, 1.0]
pval, sma, ecc, incl, raan, argp, nu, _mean, _e0, arglat, truelon, lonper = a.rv2coe(r, v)
puts "  a=#{format('%.3f', sma)} km e=#{format('%.6f', ecc)} i=#{format('%.4f', incl * 180.0 / Math::PI)} deg"
r2, v2 = a.coe2rv(pval, ecc, incl, raan, argp, nu, arglat, truelon, lonper)
puts "  round-trip r0=#{format('%.3f', r2[0])} km v1=#{format('%.6f', v2[1])} km/s"

puts "\nSGP4"
sgp4 = Vallado::SGP4
line1 = "1 00005U 58002B   00179.78495062  .00000023  00000-0  28098-4 0  4753"
line2 = "2 00005  34.2682 348.7242 1859667 331.7664  19.3264 10.82419157413667"
satrec = sgp4::Elsetrec.new
sgp4.twoline2rv(line1, line2, "c", "m", "a", sgp4::Wgs72, satrec)
ok, sr, sv = sgp4.sgp4(satrec, 0.0)
puts "  ok=#{ok} r=#{sr.map { |x| format('%.3f', x) }.join(', ')}"

puts "\nMSIS"
model = Vallado::MSIS.make_model
d, t = Vallado::MSIS.gtd7(model, 172, 29_000.0, 400.0, 60.0, -70.0, 16.0,
                          150.0, 150.0, [4.0] * 7, 48)
puts "  rho=#{format('%.6e', d[6])} kg/m^3 T=#{format('%.2f', t[2])} K"

puts "\nDTM"
coeff = File.join(VALLADO_ROOT, "datalib", "dtm_2012_NF.dat")
Dir.mktmpdir("vallado-dtm-ruby-") do |dir|
  field = " 0.0000E+00 "
  unc = (1..3).map { |i| File.join(dir, "unc#{i}.dat") }
  unc.each { |path| File.write(path, field * (18 * 24) + "\n") }
  result = Vallado::DTM.dtm2012_density(coeff, unc[0], unc[1], unc[2],
                                        180.0, 400.0, 0.0, 0.0, Math::PI,
                                        150.0, 150.0, 10.0, 10.0)
  puts "  rho=#{format('%.6e', result.ro)} g/cm^3 Tz=#{format('%.2f', result.tz)} K"
end
