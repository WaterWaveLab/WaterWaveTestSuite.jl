# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Print the name of every solver that an example defines. Each one follows a wave of docs/models.json.
for file in readdir(joinpath(@__DIR__, "examples"); join = true)
    foreach(m -> println(m[1]), eachmatch(r"^struct (\w+)"m, read(file, String)))
end
