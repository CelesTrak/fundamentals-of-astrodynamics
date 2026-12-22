require_relative "vallado_mathtimelib"

m = Vallado::MathTimeLib

raise "mag failed" unless (m.mag([3.0, 4.0, 0.0]) - 5.0).abs < 1e-12
raise "dot failed" unless (m.dot([1, 2, 3], [4, 5, 6]) - 32.0).abs < 1e-12
raise "cross failed" unless m.cross([1, 0, 0], [0, 1, 0]) == [0.0, 0.0, 1.0]
raise "matmult failed" unless m.matmult([[1, 2], [3, 4]], [[5, 6], [7, 8]], 2, 2, 2) == [[19.0, 22.0], [43.0, 50.0]]

begin
  m.matmult([[1, 2], [3]], [[5], [6]], 2, 2, 1)
  raise "ragged input accepted"
rescue RuntimeError => e
  raise unless e.message == "invalid matrix dimensions"
end

jd, jdfrac = m.jday(2000, 1, 1, 12, 0, 0.0)
raise "jday failed" unless (jd + jdfrac - 2451545.0).abs < 1e-9

puts "mathtimelib ruby smoke ok"
