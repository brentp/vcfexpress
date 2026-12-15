use std::process::Command;

fn main() {
    println!("cargo:rerun-if-env-changed=PKG_CONFIG_PATH");
    println!("cargo:rerun-if-env-changed=JSC_LIB_DIR");
    println!("cargo:rerun-if-env-changed=JSC_LIB_NAME");

    let target_os = std::env::var("CARGO_CFG_TARGET_OS").unwrap_or_default();

    if let (Ok(dir), Ok(name)) = (std::env::var("JSC_LIB_DIR"), std::env::var("JSC_LIB_NAME")) {
        println!("cargo:rustc-link-search=native={}", dir);
        println!("cargo:rustc-link-lib={}", name);
        return;
    }

    if target_os == "macos" || target_os == "ios" {
        println!("cargo:rustc-link-lib=framework=JavaScriptCore");
        return;
    }

    // Linux / BSD: probe pkg-config for JavaScriptCore (does not link GTK GUI libraries)
    let candidates = [
        "javascriptcoregtk-4.1",
        "javascriptcoregtk-6.0",
        "javascriptcoregtk-4.0",
    ];

    for pkg in candidates {
        if let Ok(output) = Command::new("pkg-config")
            .args(["--libs-only-L", "--libs-only-l", pkg])
            .output()
        {
            if output.status.success() {
                let flags = String::from_utf8_lossy(&output.stdout);
                for token in flags.split_whitespace() {
                    if let Some(path) = token.strip_prefix("-L") {
                        println!("cargo:rustc-link-search=native={}", path);
                    } else if let Some(lib) = token.strip_prefix("-l") {
                        println!("cargo:rustc-link-lib={}", lib);
                    }
                }
                return;
            }
        }
    }

    panic!(
        "Could not find JavaScriptCore via pkg-config (tried: {}). \
         Install libjavascriptcoregtk-4.1-dev (or set JSC_LIB_DIR and JSC_LIB_NAME).",
        candidates.join(", ")
    );
}
