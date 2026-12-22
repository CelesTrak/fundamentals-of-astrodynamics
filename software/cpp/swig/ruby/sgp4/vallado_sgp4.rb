require_relative "ValladoSgp4"

module Vallado
  SGP4 = ::ValladoSgp4 unless const_defined?(:SGP4)
end
