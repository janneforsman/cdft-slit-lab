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
        let canvas = eframe::web_sys::window()
            .expect("no window")
            .document()
            .expect("no document")
            .get_element_by_id("the_canvas_id")
            .expect("no element with id 'the_canvas_id'")
            .dyn_into::<eframe::web_sys::HtmlCanvasElement>()
            .expect("'the_canvas_id' is not a canvas element");

        let runner = eframe::WebRunner::new();
        runner
            .start(
                canvas,
                eframe::WebOptions::default(),
                Box::new(|_creation_context| Ok(Box::new(app::ColloidApp::default()))),
            )
            .await
            .expect("failed to start eframe web app");
    });
}
