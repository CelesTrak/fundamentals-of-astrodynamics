require_relative "ValladoDtm"

module Vallado
  DTM = ::ValladoDtm unless const_defined?(:DTM)
end
