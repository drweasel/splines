include(FetchContent)

# Dear ImGui has no CMakeLists.txt; fetch it and compile the pieces we need.
FetchContent_Declare(
  imgui
  GIT_REPOSITORY https://github.com/ocornut/imgui.git
  GIT_TAG v1.93.1
  GIT_SHALLOW TRUE
  )
FetchContent_MakeAvailable(imgui)

# Prefer a system GLFW (e.g. Homebrew), fall back to FetchContent.
find_package(glfw3 QUIET)
if (NOT glfw3_FOUND)
  find_package(glfw3 QUIET PATHS /opt/homebrew/opt/glfw /usr/local/opt/glfw)
endif ()
if (NOT glfw3_FOUND)
  FetchContent_Declare(
    glfw
    GIT_REPOSITORY https://github.com/glfw/glfw.git
    GIT_TAG 3.4
    GIT_SHALLOW TRUE
    )
  set(GLFW_BUILD_DOCS OFF CACHE BOOL "" FORCE)
  set(GLFW_BUILD_TESTS OFF CACHE BOOL "" FORCE)
  set(GLFW_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
  set(GLFW_INSTALL OFF CACHE BOOL "" FORCE)
  FetchContent_MakeAvailable(glfw)
endif ()

find_package(OpenGL REQUIRED)

add_library(imgui_backend STATIC
  ${imgui_SOURCE_DIR}/imgui.cpp
  ${imgui_SOURCE_DIR}/imgui_draw.cpp
  ${imgui_SOURCE_DIR}/imgui_tables.cpp
  ${imgui_SOURCE_DIR}/imgui_widgets.cpp
  ${imgui_SOURCE_DIR}/backends/imgui_impl_glfw.cpp
  ${imgui_SOURCE_DIR}/backends/imgui_impl_opengl3.cpp
  )

target_include_directories(imgui_backend
  PUBLIC
    ${imgui_SOURCE_DIR}
    ${imgui_SOURCE_DIR}/backends
  )

target_link_libraries(imgui_backend PUBLIC glfw OpenGL::GL)
target_compile_definitions(imgui_backend PRIVATE GL_SILENCE_DEPRECATION)

add_executable(bezier_gui bezier_gui.cpp)
target_link_libraries(bezier_gui PRIVATE Splines imgui_backend)
target_compile_definitions(bezier_gui PRIVATE GL_SILENCE_DEPRECATION)
