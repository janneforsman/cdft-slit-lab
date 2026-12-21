mod app;
mod physics;

#[cfg(not(target_arch = "wasm32"))]
fn main() -> eframe::Result<()> {
    let options = eframe::NativeOptions::default();
    eframe::run_native(
        "Colloid GvdW Lab · WDA",
        options,
        Box::new(|_creation_context| Ok(Box::new(app::ColloidApp::default()))),
    )
}

#[cfg(target_arch = "wasm32")]
fn main() {}

#[cfg(target_arch = "wasm32")]
#[wasm_bindgen::prelude::wasm_bindgen(start)]
pub fn start() {
    use eframe::wasm_bindgen::JsCast as _;
    wasm_bindgen_futures::spawn_local(async {
        let document = eframe::web_sys::window()
            .expect("no window")
            .document()
            .expect("no document");
        let canvas = document
            .get_element_by_id("the_canvas_id")
            .expect("no element with id 'the_canvas_id'")
            .dyn_into::<eframe::web_sys::HtmlCanvasElement>()
            .expect("'the_canvas_id' is not a canvas element");

        let runner = eframe::WebRunner::new();
        let started = runner
            .start(
                canvas,
                eframe::WebOptions::default(),
                Box::new(|_creation_context| Ok(Box::new(app::ColloidApp::default()))),
            )
            .await;
        if let Err(error) = started {
            show_startup_error(&document, &format!("{error:?}"));
        }
    });
}

/// Replace the blank canvas with the explanation in index.html (usually: no WebGL).
#[cfg(target_arch = "wasm32")]
fn show_startup_error(document: &eframe::web_sys::Document, detail: &str) {
    // The page normally hides overflow for the full-screen canvas; let the message scroll.
    if let Some(root) = document.document_element() {
        let _ = root.set_attribute("class", "startup-failed");
    }
    if let Some(canvas) = document.get_element_by_id("the_canvas_id") {
        let _ = canvas.set_attribute("hidden", "");
    }
    if let Some(message) = document.get_element_by_id("startup_error") {
        let _ = message.remove_attribute("hidden");
    }
    if let Some(slot) = document.get_element_by_id("startup_error_detail") {
        slot.set_text_content(Some(detail));
    }
}
