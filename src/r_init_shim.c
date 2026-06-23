// Forwards R's package init to the Rust-defined registration function.

void R_init_closecut_rust(void *dll);
void R_init_closecut(void *dll) { R_init_closecut_rust(dll); }
