require_relative "vallado_msis"

msis = Vallado::MSIS
model = msis.make_model
d, t = msis.gtd7(model, 172, 29_000.0, 400.0, 60.0, -70.0, 16.0, 150.0, 150.0, [4.0] * 7, 48)

raise "density shape failed" unless d.length == 10 && t.length == 3
raise "density magnitude failed: #{d[6]}" unless d[6] > 1e-13 && d[6] < 1e-10
raise "temperature failed" unless t[1] > 500.0 && t[2] > 500.0

puts "msis ruby smoke ok: rho=#{format('%.6e', d[6])}"
