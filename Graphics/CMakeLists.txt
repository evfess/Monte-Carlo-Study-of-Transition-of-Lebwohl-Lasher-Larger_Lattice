
cmake_minimum_required(VERSION 3.10.0)

project(smpfinal VERSION 0.1.0 LANGUAGES C CXX)


find_package(OpenGL REQUIRED)
find_package(glfw3 REQUIRED)

set(SRC 
    main.cpp
    glad.cpp    
)

add_executable(smpfinal ${SRC})

target_include_directories(smpfinal PRIVATE
    ${PROJECT_SOURCE_DIR}/dependencies/include
)

target_link_libraries(smpfinal PRIVATE 
    glfw 
    OpenGL::GL
)

