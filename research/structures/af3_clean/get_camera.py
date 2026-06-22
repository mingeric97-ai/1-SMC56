m = session.main_view.camera.position.matrix.tolist()
print("CAMERA MATRIX:")
print(m)
with open("/Users/mingsmacbook/af3_clean/camera_matrix.txt", "w") as f:
    f.write(str(m))
print("Saved to ~/af3_clean/camera_matrix.txt")
