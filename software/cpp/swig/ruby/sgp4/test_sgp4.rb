require_relative "vallado_sgp4"

sgp4 = Vallado::SGP4
line1 = "1 00005U 58002B   00179.78495062  .00000023  00000-0  28098-4 0  4753"
line2 = "2 00005  34.2682 348.7242 1859667 331.7664  19.3264 10.82419157413667"

satrec = sgp4::Elsetrec.new
sgp4.twoline2rv(line1, line2, "c", "m", "a", sgp4::Wgs72, satrec)
raise "identifier mismatch" unless satrec.satnumStr == "00005" && satrec.satnum == 5
ok, r, v = sgp4.sgp4(satrec, 0.0)

raise "SGP4 propagation failed" unless ok
raise "bad r vector" unless r.length == 3 && (r[0] - 7022.465).abs < 0.1
raise "bad v vector" unless v.length == 3 && (v[1] - 6.4059).abs < 0.01

unsupported = sgp4::Elsetrec.new
xp = line1.dup
xp[62] = "4"
sgp4.twoline2rv(xp, line2, "c", "m", "a", sgp4::Wgs72, unsupported)
raise "expected ephemeris error" unless unsupported.error == 9

puts "sgp4 ruby smoke ok: r=#{r.map { |x| format('%.3f', x) }.join(', ')}"
