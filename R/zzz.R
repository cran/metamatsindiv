# Package load hooks

.onLoad <- function(libname, pkgname) {
  # Register C++ model functions so they can be called via R_GetCCallable
  register_model_functions()
}
