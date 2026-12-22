require_relative "ValladoMsis"

module Vallado
  MSIS = ::ValladoMsis unless const_defined?(:MSIS)
end
