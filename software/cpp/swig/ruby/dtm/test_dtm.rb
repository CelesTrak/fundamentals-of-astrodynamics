require "tmpdir"
require_relative "vallado_dtm"

dtm = Vallado::DTM
root = File.expand_path("../../../../..", __dir__)
coeff = File.join(root, "datalib", "dtm_2012_NF.dat")
raise "missing DTM coefficient file: #{coeff}" unless File.file?(coeff)

Dir.mktmpdir("vallado-dtm-ruby-") do |dir|
  field = " 0.0000E+00 "
  unc = (1..3).map { |i| File.join(dir, "unc#{i}.dat") }
  unc.each { |path| File.write(path, field * (18 * 24) + "\n") }

  r = dtm.dtm2012_density(coeff, unc[0], unc[1], unc[2],
                          180.0, 400.0, 0.0, 0.0, Math::PI,
                          150.0, 150.0, 10.0, 10.0)
  raise "density failed" unless r.ro > 0.0 && r.tz > 200.0 && r.tinf > r.tz
  puts "dtm ruby smoke ok: rho=#{format('%.6e', r.ro)}"
end
