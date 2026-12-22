%include "typemaps.i"
%include "std_string.i"
%include "std_vector.i"

%{
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>
%}

%typemap(in) char [130] (char tmp[130]) {
  VALUE str = $input;
  StringValue(str);
  const char *s = StringValueCStr(str);
  std::strncpy(tmp, s, sizeof(tmp) - 1);
  tmp[sizeof(tmp) - 1] = '\0';
  $1 = tmp;
}

%typemap(in) const char [6] (char tmp[6]) {
  VALUE str = $input;
  StringValue(str);
  const char *s = StringValueCStr(str);
  std::strncpy(tmp, s, sizeof(tmp) - 1);
  tmp[sizeof(tmp) - 1] = '\0';
  $1 = tmp;
}

%typemap(in) double [3] (double tmp[3]) {
  if (TYPE($input) != T_ARRAY || RARRAY_LEN($input) != 3) {
    rb_raise(rb_eArgError, "expected an Array of length 3");
  }
  for (long i = 0; i < 3; ++i) {
    tmp[i] = NUM2DBL(rb_ary_entry($input, i));
  }
  $1 = tmp;
}

%typemap(in, numinputs=0) double RUBY_VEC3_OUT[3] (double tmp[3]) {
  $1 = tmp;
}

%typemap(argout) double RUBY_VEC3_OUT[3] {
  VALUE ary = rb_ary_new2(3);
  for (long i = 0; i < 3; ++i) {
    rb_ary_push(ary, rb_float_new($1[i]));
  }
  $result = SWIG_AppendOutput($result, ary);
}

%typemap(in) std::vector<double> (std::vector<double> tmp) {
  if (TYPE($input) != T_ARRAY) {
    rb_raise(rb_eArgError, "expected an Array");
  }
  const long n = RARRAY_LEN($input);
  tmp.reserve(static_cast<size_t>(n));
  for (long i = 0; i < n; ++i) {
    tmp.push_back(NUM2DBL(rb_ary_entry($input, i)));
  }
  $1 = tmp;
}

%typemap(in) std::vector< std::vector<double> > (std::vector< std::vector<double> > tmp) {
  if (TYPE($input) != T_ARRAY) {
    rb_raise(rb_eArgError, "expected a nested Array");
  }
  const long rows = RARRAY_LEN($input);
  tmp.reserve(static_cast<size_t>(rows));
  for (long i = 0; i < rows; ++i) {
    VALUE row = rb_ary_entry($input, i);
    if (TYPE(row) != T_ARRAY) {
      rb_raise(rb_eArgError, "expected a nested Array");
    }
    const long cols = RARRAY_LEN(row);
    std::vector<double> outrow;
    outrow.reserve(static_cast<size_t>(cols));
    for (long j = 0; j < cols; ++j) {
      outrow.push_back(NUM2DBL(rb_ary_entry(row, j)));
    }
    tmp.push_back(outrow);
  }
  $1 = tmp;
}

%typemap(out) std::vector<double> {
  const std::vector<double>& out = $1;
  VALUE ary = rb_ary_new2(static_cast<long>(out.size()));
  for (size_t i = 0; i < out.size(); ++i) {
    rb_ary_push(ary, rb_float_new(out[i]));
  }
  $result = ary;
}

%typemap(out) std::vector<int> {
  const std::vector<int>& out = $1;
  VALUE ary = rb_ary_new2(static_cast<long>(out.size()));
  for (size_t i = 0; i < out.size(); ++i) {
    rb_ary_push(ary, INT2NUM(out[i]));
  }
  $result = ary;
}

%typemap(out) std::vector< std::vector<double> > {
  const std::vector< std::vector<double> >& out = $1;
  VALUE outer = rb_ary_new2(static_cast<long>(out.size()));
  for (size_t i = 0; i < out.size(); ++i) {
    VALUE row = rb_ary_new2(static_cast<long>(out[i].size()));
    for (size_t j = 0; j < out[i].size(); ++j) {
      rb_ary_push(row, rb_float_new(out[i][j]));
    }
    rb_ary_push(outer, row);
  }
  $result = outer;
}

%exception {
  try {
    $action
  } catch (const std::exception& e) {
    rb_raise(rb_eRuntimeError, "%s", e.what());
  }
}
