//! Desktop GUI: serves the embedded single-file interactive lab
//! (Rust core compiled to WASM, base64-embedded in web/index.html)
//! on 127.0.0.1 and opens the browser. Fully offline, zero crates.
//! Closing this console window stops the simulator.

use std::io::{Read, Write};
use std::net::TcpListener;

const UI: &str = include_str!("../../web/index.html");

fn open_browser(url: &str) {
    #[cfg(target_os = "windows")]
    {
        let _ = std::process::Command::new("cmd")
            .args(["/C", "start", "", url])
            .spawn();
    }
    #[cfg(target_os = "macos")]
    {
        let _ = std::process::Command::new("open").arg(url).spawn();
    }
    #[cfg(all(unix, not(target_os = "macos")))]
    {
        let _ = std::process::Command::new("xdg-open").arg(url).spawn();
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let no_open = args.iter().any(|a| a == "--no-open");
    let mut port: u16 = 8771;
    for w in args.windows(2) {
        if w[0] == "--port" {
            port = w[1].parse().unwrap_or(8771);
        }
    }
    let mut listener = None;
    for p in port..port + 30 {
        if let Ok(l) = TcpListener::bind(("127.0.0.1", p)) {
            port = p;
            listener = Some(l);
            break;
        }
    }
    let listener = listener.expect("could not bind a local port");
    let url = format!("http://127.0.0.1:{port}/");
    println!("Spider-web vibration lab (Rust core, offline)");
    println!("Open {url}  — close this window to stop.");
    if !no_open {
        open_browser(&url);
    }
    for stream in listener.incoming() {
        if let Ok(mut stream) = stream {
            std::thread::spawn(move || {
                let mut buf = [0u8; 4096];
                let _ = stream.read(&mut buf);
                let resp = format!(
                    "HTTP/1.1 200 OK\r\nContent-Type: text/html; charset=utf-8\r\nContent-Length: {}\r\nCache-Control: no-store\r\nConnection: close\r\n\r\n{}",
                    UI.len(),
                    UI
                );
                let _ = stream.write_all(resp.as_bytes());
            });
        }
    }
}
